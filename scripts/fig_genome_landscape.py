import pandas as pd
from pycirclize import Circos
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

fai_file = "assembly/YHK116.final.fasta.fai"
snpden_file = "circos/YHK116.hardfiltered.snpden"
gc_file = "circos/GC.100000windows.tsv"
cds_density_file = "circos/CDS_100kb_windows.tsv"
gene_density_file = "circos/gene_100kb_windows.tsv"
busco_file = "circos/busco_complete_duplicated_100kb.tsv"
te_file = "circos/TE_100kb_windows.tsv"
viral_file = "tables/viral_element_positions.csv"
output_file = "plots/genome_landscape.pdf"
output_png  = "plots/genome_landscape.png"

scaffold_lengths = {}
with open(fai_file) as f:
    for line in f:
        parts = line.strip().split("\t")
        scaffold_name_full = parts[0]
        length = int(parts[1])
        scaffold_lengths[scaffold_name_full] = length

snpden_df = pd.read_csv(snpden_file, sep="\t")

gc_df = pd.read_csv(gc_file, sep="\t", comment="#", header=None)
gc_df.columns = ["CHROM", "start", "end", "pct_at", "pct_gc", "num_A", "num_C", "num_G", "num_T", "num_N", "num_oth", "seq_len"]

cds_df = pd.read_csv(cds_density_file, sep="\t")

gene_df = pd.read_csv(gene_density_file, sep="\t")

busco_df = pd.read_csv(busco_file, sep="\t")
busco_df["count_per_kb"] = busco_df["count"] / ((busco_df["end"] - busco_df["start"]) / 1000)

te_df = pd.read_csv(te_file, sep="\t")
te_df["count_per_kb"] = te_df["count"] / ((te_df["end"] - te_df["start"]) / 1000)

# Viral hallmark gene positions, colours set by scripts/fig_viral_elements.R
viral_df = pd.read_csv(viral_file)
# ticks are drawn at a constant angular width, so convert that width to bp
genome_bp = sum(l for l in scaffold_lengths.values() if l >= 40000)
tick_half_bp = genome_bp * 0.0013

filtered_scaffold_lengths = {s: l for s, l in scaffold_lengths.items() if l >= 40000}

circos = Circos(filtered_scaffold_lengths, start=5, end=360, space=0)

# SNP: rose, GC: indigo, CDS: purple, BUSCO: green, TE: sand
snp_cmap = LinearSegmentedColormap.from_list("snp_muted", ["#FFFFFF", "#CC6677"])
gc_cmap = LinearSegmentedColormap.from_list("gc_muted", ["#FFFFFF", "#332288"])
cds_cmap = LinearSegmentedColormap.from_list("cds_muted", ["#FFFFFF", "#AA4499"])
busco_cmap = LinearSegmentedColormap.from_list("busco_muted", ["#FFFFFF", "#117733"])
gene_cmap = LinearSegmentedColormap.from_list("gene_muted", ["#FFFFFF", "#44AA99"])
te_cmap = LinearSegmentedColormap.from_list("te_muted", ["#FFFFFF", "#DDCC77"])

snp_vmin = snpden_df["VARIANTS/KB"].min()
snp_vmax = snpden_df["VARIANTS/KB"].max()
snp_norm = plt.Normalize(vmin=snp_vmin, vmax=snp_vmax)

gc_vmin = gc_df["pct_gc"].min()
gc_vmax = gc_df["pct_gc"].max()
gc_norm = plt.Normalize(vmin=gc_vmin, vmax=gc_vmax)

cds_vmin = cds_df["base_density"].min()
cds_vmax = cds_df["base_density"].max()
cds_norm = plt.Normalize(vmin=cds_vmin, vmax=cds_vmax)

gene_vmin = gene_df["base_density"].min()
gene_vmax = gene_df["base_density"].max()
gene_norm = plt.Normalize(vmin=gene_vmin, vmax=gene_vmax)

busco_vmin = busco_df["count_per_kb"].min()
busco_vmax = busco_df["count_per_kb"].max()
busco_norm = plt.Normalize(vmin=busco_vmin, vmax=busco_vmax)

te_vmin = te_df["base_density"].min()
te_vmax = te_df["base_density"].max()
te_norm = plt.Normalize(vmin=te_vmin, vmax=te_vmax)

center_height = 26
n_sector = 6
outer_data_r = 92
panel_height = (outer_data_r - center_height)/n_sector

for idx, sector in enumerate(circos.sectors):
    sector.axis(fc="none", ec="lightgrey", lw=0.5)
    scaffold_num = int(sector.name.replace("scaffold_", ""))
    if scaffold_num % 10 == 0:
        sector.text(f"{scaffold_num}", r=104, size=8)

    snp_track = sector.add_track((center_height+panel_height*(n_sector-6), center_height+panel_height*(n_sector-5)-1), r_pad_ratio=0)
    scaffold_snpden = snpden_df[snpden_df["CHROM"] == sector.name]
    if not scaffold_snpden.empty:
        starts = scaffold_snpden["BIN_START"].tolist()
        values = scaffold_snpden["VARIANTS/KB"].tolist()
        scaffold_len = scaffold_lengths[sector.name]
        for start, value in zip(starts, values):
            end = min(start + 10000, scaffold_len)
            color = snp_cmap(snp_norm(value))
            snp_track.rect(start, end, fc=color, ec="none")

    gc_track = sector.add_track((center_height+panel_height*(n_sector-2), center_height+panel_height*(n_sector-1)-1), r_pad_ratio=0)
    scaffold_gc = gc_df[gc_df["CHROM"] == sector.name]
    if not scaffold_gc.empty:
        starts = scaffold_gc["start"].tolist()
        ends = scaffold_gc["end"].tolist()
        values = scaffold_gc["pct_gc"].tolist()
        scaffold_len = scaffold_lengths[sector.name]
        for start, end, value in zip(starts, ends, values):
            end = min(end, scaffold_len)
            color = gc_cmap(gc_norm(value))
            gc_track.rect(start, end, fc=color, ec="none")

    cds_track = sector.add_track((center_height+panel_height*(n_sector-4), center_height+panel_height*(n_sector-3)-1), r_pad_ratio=0)
    scaffold_cds = cds_df[cds_df["scaffold"] == sector.name]
    if not scaffold_cds.empty:
        starts = scaffold_cds["start"].tolist()
        ends = scaffold_cds["end"].tolist()
        values = scaffold_cds["base_density"].tolist()
        scaffold_len = scaffold_lengths[sector.name]
        for start, end, value in zip(starts, ends, values):
            end = min(end, scaffold_len)
            color = cds_cmap(cds_norm(value))
            cds_track.rect(start, end, fc=color, ec="none")

    busco_track = sector.add_track((center_height+panel_height*(n_sector-5), center_height+panel_height*(n_sector-4)-1), r_pad_ratio=0)
    scaffold_busco = busco_df[busco_df["scaffold"] == sector.name]
    if not scaffold_busco.empty:
        starts = scaffold_busco["start"].tolist()
        ends = scaffold_busco["end"].tolist()
        values = scaffold_busco["count_per_kb"].tolist()
        scaffold_len = scaffold_lengths[sector.name]
        for start, end, value in zip(starts, ends, values):
            end = min(end, scaffold_len)
            color = busco_cmap(busco_norm(value))
            busco_track.rect(start, end, fc=color, ec="none")

    gene_track = sector.add_track((center_height+panel_height*(n_sector-3), center_height+panel_height*(n_sector-2)-1), r_pad_ratio=0)
    scaffold_gene = gene_df[gene_df["scaffold"] == sector.name]
    if not scaffold_gene.empty:
        scaffold_len = scaffold_lengths[sector.name]
        for start, end, value in zip(scaffold_gene["start"], scaffold_gene["end"], scaffold_gene["base_density"]):
            gene_track.rect(start, min(end, scaffold_len), fc=gene_cmap(gene_norm(value)), ec="none")

    te_track = sector.add_track((center_height+panel_height*(n_sector-1), center_height+panel_height*(n_sector-0)-1), r_pad_ratio=0)
    scaffold_te = te_df[te_df["scaffold"] == sector.name]
    if not scaffold_te.empty:
        starts = scaffold_te["start"].tolist()
        ends = scaffold_te["end"].tolist()
        values = scaffold_te["base_density"].tolist()
        scaffold_len = scaffold_lengths[sector.name]
        for start, end, value in zip(starts, ends, values):
            end = min(end, scaffold_len)
            color = te_cmap(te_norm(value))
            te_track.rect(start, end, fc=color, ec="none")

    # Viral hallmark genes, drawn as ticks outside the data tracks
    viral_track = sector.add_track((outer_data_r + 1, outer_data_r + 7), r_pad_ratio=0)
    hits = viral_df[viral_df["scaffold"] == sector.name]
    for _, h in hits.iterrows():
        viral_track.rect(max(h["start"] - tick_half_bp, 0),
                         min(h["start"] + tick_half_bp, scaffold_lengths[sector.name]),
                         fc=h["colour"], ec="none")


track_labels = ["SNPs", "GC%", "CDS", "BUSCO", "TEs"]
r_labels = [center_height+panel_height*(n_sector-4.5), center_height+panel_height*(n_sector-3.5), 
center_height+panel_height*(n_sector-2.5), center_height+panel_height*(n_sector-1.5), center_height+panel_height*(n_sector-0.5)]

fig = circos.plotfig()

track_labels = ["SNPs", "BUSCO", "CDS", "Genes", "GC%", "TEs", "Viral"]

# center radius per track, -4.5 innermost to -0.5 outermost
r_labels = [center_height + panel_height * (n_sector - k + 0.5) for k in (6, 5, 4, 3, 2, 1)]
r_labels.append(outer_data_r + 4)

for label, r in zip(track_labels, r_labels):
    circos.ax.text(
        np.deg2rad(2.2),
        r,
        label, 
        va="center",
        fontsize=7.5,
        fontweight="bold",
        rotation=90,
    )


snp_sm = plt.cm.ScalarMappable(cmap=snp_cmap, norm=snp_norm)
snp_sm.set_array([])
gc_sm = plt.cm.ScalarMappable(cmap=gc_cmap, norm=gc_norm)
gc_sm.set_array([])
cds_sm = plt.cm.ScalarMappable(cmap=cds_cmap, norm=cds_norm)
cds_sm.set_array([])
busco_sm = plt.cm.ScalarMappable(cmap=busco_cmap, norm=busco_norm)
busco_sm.set_array([])
gene_sm = plt.cm.ScalarMappable(cmap=gene_cmap, norm=gene_norm)
gene_sm.set_array([])
te_sm = plt.cm.ScalarMappable(cmap=te_cmap, norm=te_norm)
te_sm.set_array([])

# heatmap colorbars, two columns by three rows below the plot
CB_LEFT   = 0.00   # x of the left column
CB_RIGHT  = 0.17   # x of the right column
CB_TOP    = 0.02   # y of the top row
CB_ROW    = 0.085  # vertical pitch between rows
CB_W      = 0.13   # colorbar width
CB_H      = 0.018  # colorbar height

def add_horizontal_colorbar(sm, col, row, label):
    x = CB_LEFT if col == 0 else CB_RIGHT
    y = CB_TOP - row * CB_ROW
    cax = fig.add_axes([x, y, CB_W, CB_H])
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_label(label, size=9, labelpad=4)
    cbar.ax.tick_params(labelsize=7, pad=2)

add_horizontal_colorbar(cds_sm,   0, 0, "CDS Density (%)")
add_horizontal_colorbar(gene_sm,  1, 0, "Gene Density (%)")
add_horizontal_colorbar(snp_sm,   0, 1, "SNP Density (count/kb)")
add_horizontal_colorbar(gc_sm,    1, 1, "GC Content (%)")
add_horizontal_colorbar(busco_sm, 0, 2, "BUSCO Density (gene/kb)")
add_horizontal_colorbar(te_sm,    1, 2, "TE Density (%)")

# viral hallmark classes, one swatch per marker, same colours as the viral figure
vclasses = viral_df.drop_duplicates("class")[["class", "colour"]].values.tolist()
vax = fig.add_axes([CB_LEFT, CB_TOP - 3.6 * CB_ROW, CB_W * 3.2, CB_H * 2.2])
slots = [len(lab) + 6 for lab, _ in vclasses]
vax.set_xlim(0, sum(slots)); vax.set_ylim(0, 1); vax.axis("off")
x = 0
for (lab, col), w in zip(vclasses, slots):
    vax.add_patch(plt.Rectangle((x, 0.25), 2.0, 0.5, fc=col, ec="none"))
    vax.text(x + 3.0, 0.5, lab, size=11, va="center", ha="left")
    x += w
vax.text(0, 1.0, "Viral hallmark gene", size=11, va="bottom", ha="left")


fig.savefig(output_file, dpi=300, bbox_inches="tight")
fig.savefig(output_png, dpi=150, bbox_inches="tight")

print(f"Publication-quality plot saved to {output_file}")
