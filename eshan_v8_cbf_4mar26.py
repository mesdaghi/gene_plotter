#!/usr/bin/env python3

import os
import sys
import time
import multiprocessing as mp
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import use as mpl_use
from matplotlib.patches import Rectangle, FancyArrow
from Bio.PDB import PDBParser

mpl_use("Agg")  # Safe for multiprocessing

# ============================================================
# CONFIG
# ============================================================

models_dir = "./models"

# ============================================================
# GFF PARSING
# ============================================================

def parse_attributes(attr_str):
    return dict(item.split("=", 1) for item in str(attr_str).split(";") if "=" in item)

def load_gff(gff_file):
    colnames = ["seqid","source","type","start","end","score","strand","phase","attributes"]
    gff = pd.read_csv(gff_file, sep="\t", comment="#", names=colnames, dtype=str)
    gff[["start","end"]] = gff[["start","end"]].astype(int)
    return gff

def parse_gff_for_parent(gff, parent_id):
    gene_rows = gff[gff["type"].isin(["gene","protein_coding_gene"])]
    gene_row = None
    gene_id = None

    for _, row in gene_rows.iterrows():
        attrs = parse_attributes(row["attributes"])
        if parent_id == attrs.get("ID") or parent_id == attrs.get("Name"):
            gene_row = row
            gene_id = attrs.get("ID")
            break

    if gene_row is None:
        for _, row in gene_rows.iterrows():
            attrs = parse_attributes(row["attributes"])
            if attrs.get("Name","").startswith(parent_id):
                gene_row = row
                gene_id = attrs.get("ID")
                break

    if gene_row is None:
        for _, row in gff[gff["type"].isin(["mRNA","transcript"])].iterrows():
            attrs = parse_attributes(row["attributes"])
            if parent_id == attrs.get("ID") or attrs.get("Name","").startswith(parent_id):
                gene_row = row
                gene_id = attrs.get("Parent")
                break

    if gene_row is None:
        raise ValueError(f"Parent ID {parent_id} not found in GFF.")

    strand = gene_row["strand"]
    gene_start, gene_end = int(gene_row["start"]), int(gene_row["end"])

    transcripts = []
    tx_rows = gff[gff["type"].isin(["mRNA","transcript"])]

    for _, row in tx_rows.iterrows():
        attrs = parse_attributes(row["attributes"])
        if attrs.get("Parent") == gene_id:
            transcripts.append({"id": attrs.get("ID"), "cds": []})

    tx_map = {tx["id"]: tx for tx in transcripts}

    for _, row in gff[gff["type"] == "CDS"].iterrows():
        attrs = parse_attributes(row["attributes"])
        parent = attrs.get("Parent")
        if parent in tx_map:
            phase = row["phase"] if not pd.isna(row["phase"]) else None
            tx_map[parent]["cds"].append((int(row["start"]), int(row["end"]), phase))

    for tx in transcripts:
        cds_sorted = sorted(tx["cds"], key=lambda x: x[0], reverse=(strand == "-"))
        prev_frame, prev_len = 0, 0
        new = []
        for start, end, ph in cds_sorted:
            length = end - start + 1
            if ph is None:
                ph = prev_frame
            frame = (prev_frame + prev_len) % 3
            new.append((start, end, ph, frame))
            prev_frame = frame
            prev_len = length
        tx["cds"] = new

    return gene_start, gene_end, strand, transcripts

# ============================================================
# GENE SCHEMATIC
# ============================================================

def plot_gene(ax, transcripts, strand, x_min, x_max, label=None):
    color_map = {0: "navy", 1: "orange", 2: "green"}
    y = 1

    for tx in transcripts:

        cds_blocks = tx["cds"]
        if not cds_blocks:
            continue

        cds_starts = [min(s, e) for s, e, *_ in cds_blocks]
        cds_ends = [max(s, e) for s, e, *_ in cds_blocks]
        cds_min, cds_max = min(cds_starts), max(cds_ends)

        # Draw main transcript line
        ax.hlines(y, cds_min, cds_max, lw=1.5, color="black")

        # Draw CDS blocks
        for s, e, ph, frame in cds_blocks:
            ax.add_patch(Rectangle(
                (s, y-0.1),
                e-s,
                0.2,
                facecolor=color_map.get(frame,"grey"),
                edgecolor="black"
            ))

        # Arrow head beyond transcript line with small gap
        arrow_gap = max((cds_max - cds_min) // 100, 10)
        arrow_length = max((cds_max - cds_min) // 20, 50)

        if strand == "+":
            arrow_start = cds_max + arrow_gap
            dx = arrow_length
        else:
            arrow_start = cds_min - arrow_gap
            dx = -arrow_length

        ax.add_patch(FancyArrow(
            arrow_start, y, dx, 0,
            width=0.1,
            length_includes_head=True,
            head_width=0.3,
            head_length=arrow_length,
            color='black'
        ))

        y += 1

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(0.5, y)
    ax.set_yticks([])
    ax.set_title(label)
    ax.axis("off")

# ============================================================
# pLDDT RIBBON
# ============================================================

def extract_plddt_from_pdb(pdb_file):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("model", pdb_file)
    return [a.get_bfactor() for a in structure.get_atoms() if a.get_name() == "CA"]

def plddt_color(v):
    if v < 50: return "#ff7143"
    if v < 70: return "#ffd539"
    if v < 90: return "#49c4ee"
    return "#004cca"

def plot_plddt_ribbon(ax, plddt, cds_intervals, x_min, x_max):
    if not cds_intervals or not plddt:
        ax.axis("off")
        return

    aa_index = 0
    y_center = 0.5
    height = 0.2

    for start, end in cds_intervals:
        aa_len = (end - start + 1) // 3
        if aa_len <= 0:
            continue
        for i in range(aa_len):
            if aa_index >= len(plddt):
                break
            x = start + (i * 3)
            ax.add_patch(Rectangle(
                (x, y_center - height/2),
                3,
                height,
                facecolor=plddt_color(plddt[aa_index]),
                edgecolor="none"
            ))
            aa_index += 1

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(0.4, 0.6)
    ax.axis("off")

# ============================================================
# STRUCTURE CARTOON
# ============================================================

def plot_structure_cartoon(ax, pdb_path):
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("model", pdb_path)
    except:
        ax.axis("off")
        return

    coords = []
    colors = []

    for model in structure:
        for chain in model:
            chain_coords = []
            chain_colors = []
            for res in chain:
                if "CA" in res:
                    atom = res["CA"]
                    chain_coords.append(atom.coord[:2])
                    chain_colors.append(plddt_color(atom.get_bfactor()))
            if chain_coords:
                coords.append(chain_coords)
                colors.append(chain_colors)

    if not coords:
        ax.axis("off")
        return

    all_x = [x for chain in coords for x, y in chain]
    all_y = [y for chain in coords for x, y in chain]

    ax.set_aspect("equal")
    ax.set_xlim(min(all_x), max(all_x))
    ax.set_ylim(min(all_y), max(all_y))

    for chain_coords, chain_colors in zip(coords, colors):
        xs, ys = zip(*chain_coords)
        for i in range(len(xs)-1):
            ax.plot([xs[i], xs[i+1]], [ys[i], ys[i+1]], color=chain_colors[i], lw=2)
        ax.scatter(xs, ys, c=chain_colors, s=10)

    ax.axis("off")

# ============================================================
# MAIN FIGURE
# ============================================================

def make_gene_figure(parent_id, gff, out_png):
    gene_start, gene_end, strand, transcripts = parse_gff_for_parent(gff, parent_id)

    # Compute shared x-axis limits
    max_extension = 0
    for tx in transcripts:
        if not tx["cds"]:
            continue
        cds_min = min(s for s, e, *_ in tx["cds"])
        cds_max = max(e for s, e, *_ in tx["cds"])
        gap = max((cds_max - cds_min) // 100, 10)
        length = max((cds_max - cds_min) // 20, 50)
        max_extension = max(max_extension, gap + length)

    if strand == "+":
        x_min, x_max = gene_start, gene_end + max_extension
    else:
        x_min, x_max = gene_start - max_extension, gene_end

    height_ratios = []
    for tx in transcripts:
        height_ratios.append(1)
        pdb_path = os.path.join(models_dir, f"{tx['id']}.pdb")
        if os.path.exists(pdb_path):
            height_ratios += [0.25, 0.6]

    panel_count = len(height_ratios)
    fig, axes = plt.subplots(panel_count, 1, figsize=(16, 2.5 * panel_count), gridspec_kw={"height_ratios": height_ratios})
    if panel_count == 1:
        axes = [axes]

    ax_index = 0
    for tx in transcripts:
        plot_gene(axes[ax_index], [tx], strand, x_min, x_max, label=tx["id"])
        ax_index += 1

        pdb_path = os.path.join(models_dir, f"{tx['id']}.pdb")
        if os.path.exists(pdb_path):
            cds_intervals = [(s, e) for s, e, *_ in tx["cds"]]
            plddt = extract_plddt_from_pdb(pdb_path)
            plot_plddt_ribbon(axes[ax_index], plddt, cds_intervals, x_min, x_max)
            ax_index += 1

            plot_structure_cartoon(axes[ax_index], pdb_path)
            ax_index += 1

    plt.subplots_adjust(hspace=0.4)
    plt.savefig(out_png, dpi=600, bbox_inches="tight")
    plt.close()

# ============================================================
# WORKER
# ============================================================

def process_parent(args):
    parent_id, gff = args
    try:
        out_png = f"{parent_id}_multi_transcript.png"
        make_gene_figure(parent_id, gff, out_png)
        return f"{parent_id} done."
    except Exception as e:
        return f"{parent_id} error: {e}"

# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python script.py <GFF_FILE> <PARENT_LIST_FILE>")
        sys.exit(1)

    gff_file, parent_list_file = sys.argv[1], sys.argv[2]
    gff = load_gff(gff_file)

    with open(parent_list_file) as f:
        parent_ids = [line.strip() for line in f if line.strip()]

    start_time = time.time()
    ncpu = min(mp.cpu_count(), len(parent_ids))
    print(f"Using {ncpu} CPU cores...\n")

    with mp.Pool(ncpu, maxtasksperchild=1) as pool:
        for result in pool.imap_unordered(process_parent, [(pid, gff) for pid in parent_ids]):
            print(result)

    print(f"\nTotal runtime: {time.time()-start_time:.1f} s")
