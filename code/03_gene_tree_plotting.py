from __future__ import annotations

import argparse
import os

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from pipeline_utils import (
    apply_filters,
    ensure_directory,
    load_config,
    resolve_path,
)


def summarize_and_plot(df: pd.DataFrame, output_png: str, ancestor_order: list[str], filter_description: str) -> None:
    if df.empty:
        print("No rows remain after filtering. Skipping plot generation.")
        return

    counts = df["ancestor_taxonomy"].fillna("Unassigned").value_counts().reset_index()
    counts.columns = ["ancestor_taxonomy", "gene_count"]

    if ancestor_order:
        counts["ancestor_taxonomy"] = pd.Categorical(counts["ancestor_taxonomy"], categories=ancestor_order, ordered=True)
        counts = counts.sort_values("ancestor_taxonomy").dropna(subset=["ancestor_taxonomy"])
        counts["ancestor_taxonomy"] = counts["ancestor_taxonomy"].astype(str)

    counts["cumulative_gene_count"] = counts["gene_count"].cumsum()
    counts["cumulative_fraction"] = counts["cumulative_gene_count"] / counts["gene_count"].sum()

    sns.set_theme(style="white")
    fig, ax1 = plt.subplots(figsize=(12, 8))

    palette = sns.color_palette("mako", n_colors=len(counts))
    sns.barplot(data=counts, x="ancestor_taxonomy", y="gene_count", ax=ax1, palette=palette, alpha=0.8)
    ax1.set_title(f"Ensembl Gene Tree Ancestors\n{filter_description}", fontsize=14, pad=20)
    ax1.set_xlabel("Ancestor taxonomy", fontsize=12)
    ax1.set_ylabel("Gene count", fontsize=12)
    ax1.tick_params(axis="x", rotation=45)
    ax1.grid(axis='y', linestyle='--', alpha=0.7)

    ax2 = ax1.twinx()
    positions = list(range(len(counts)))
    ax2.plot(positions, counts["cumulative_fraction"], marker="o", color="#e74c3c", linewidth=2.5, label="Cumulative Fraction")
    ax2.set_ylabel("Cumulative fraction", fontsize=12, color="#e74c3c")
    ax2.tick_params(axis='y', labelcolor="#e74c3c")
    ax2.set_ylim(0, 1.05)

    plt.tight_layout()
    plt.savefig(output_png, dpi=300)
    plt.close(fig)
    print(f"Saved plot to {output_png}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Ensembl gene-tree ancestor summaries.")
    parser.add_argument("--species", required=True, choices=["human", "mouse"], help="Species key from config.json")
    parser.add_argument("--gene-set", dest="gene_set", default=None, help="Gene set name to use")
    parser.add_argument("--config", default="config.json", help="Path to the pipeline config file")
    args = parser.parse_args()

    config_path = resolve_path(os.path.dirname(os.path.abspath(__file__)), args.config)
    config = load_config(config_path)
    
    results_base = resolve_path(config["base_path"], config["results_dir"])
    species_dir = os.path.join(results_base, args.species)
    plots_dir = os.path.join(species_dir, "plots")
    ensure_directory(plots_dir)

    resolved_gene_set = args.gene_set or config["target_species_info"][args.species]["default_gene_set"]
    ancestor_file = os.path.join(results_base, f"gene_tree_ancestor_records_{args.species}_{resolved_gene_set}.csv")
    if not os.path.exists(ancestor_file):
        print(f"Ancestor file not found: {ancestor_file}")
        return

    df = pd.read_csv(ancestor_file)
    
    filtered_df, filter_desc = apply_filters(df, config)
    summary_file = os.path.join(species_dir, f"gene_tree_ancestor_summary_{args.species}_{resolved_gene_set}.csv")
    filtered_df.to_csv(summary_file, index=False)
    
    output_png = os.path.join(plots_dir, f"ancestor_dist_{args.species}_{resolved_gene_set}.png")
    summarize_and_plot(filtered_df, output_png, config.get("ancestor_taxonomy_order", []), filter_desc)

    if "avg_log2FC" in filtered_df.columns:
        up_df = filtered_df[filtered_df["avg_log2FC"] > 0.5]
        up_png = os.path.join(plots_dir, f"ancestor_dist_{args.species}_{resolved_gene_set}_up.png")
        summarize_and_plot(up_df, up_png, config.get("ancestor_taxonomy_order", []), f"{filter_desc}; LFC > 0.5")

        down_df = filtered_df[filtered_df["avg_log2FC"] < -0.5]
        down_png = os.path.join(plots_dir, f"ancestor_dist_{args.species}_{resolved_gene_set}_down.png")
        summarize_and_plot(down_df, down_png, config.get("ancestor_taxonomy_order", []), f"{filter_desc}; LFC < -0.5")


if __name__ == "__main__":
    main()
