from __future__ import annotations

import argparse
import os
from collections import defaultdict
from urllib.parse import urlencode
from xml.etree import ElementTree as ET

import pandas as pd

from pipeline_utils import (
    choose_ancestor_record,
    ensure_directory,
    extract_event_type,
    extract_support_value,
    extract_taxonomy_records,
    extract_tree_stable_id,
    fetch_text,
    get_retry_session,
    get_species_config,
    load_config,
    load_gene_set_dataframe,
    make_request_headers,
    normalize_label,
    resolve_path,
    taxon_rank_map,
)


def fetch_gene_tree_xml_by_id(session, config: dict, species_key: str, ensembl_id: str) -> str:
    species_info = get_species_config(config, species_key)
    base_url = config["api"]["ensembl_rest_base_url"].rstrip("/")
    timeout = int(config["api"].get("request_timeout", 60))
    ensembl_species_name = species_info["ensembl_name"]
    tree_url = f"{base_url}/genetree/member/id/{ensembl_species_name}/{ensembl_id}"
    params = {
        "content-type": "text/x-phyloxml+xml",
        "sequence": "none",
        "compara": "vertebrates",
    }
    query_url = f"{tree_url}?{urlencode(params)}"
    headers = make_request_headers("text/x-phyloxml+xml")
    return fetch_text(session, query_url, timeout=timeout, headers=headers)


def summarize_gene_tree(xml_text: str, ancestor_order: list[str]) -> dict:
    root = ET.fromstring(xml_text)
    stable_id = extract_tree_stable_id(root)
    records = extract_taxonomy_records(root)
    rank_map = taxon_rank_map(ancestor_order)
    ancestor_record, match_mode = choose_ancestor_record(records, rank_map)

    if ancestor_record is None:
        return {
            "gene_tree_stable_id": stable_id,
            "ancestor_taxonomy": None,
            "ancestor_taxon_id": None,
            "ancestor_common_name": None,
            "ancestor_rank": None,
            "ancestor_depth": None,
            "ancestor_support": None,
            "ancestor_branch_length": None,
            "ancestor_event_type": None,
            "match_mode": match_mode,
            "taxonomy_node_count": len(records),
        }

    ancestor_name = ancestor_record.get("scientific_name") or ancestor_record.get("common_name")
    return {
        "gene_tree_stable_id": stable_id,
        "ancestor_taxonomy": ancestor_name,
        "ancestor_taxon_id": ancestor_record.get("taxon_id"),
        "ancestor_common_name": ancestor_record.get("common_name"),
        "ancestor_rank": rank_map.get(normalize_label(ancestor_name)),
        "ancestor_depth": ancestor_record.get("depth"),
        "ancestor_support": extract_support_value(ancestor_record),
        "ancestor_branch_length": ancestor_record.get("branch_length"),
        "ancestor_event_type": extract_event_type(ancestor_record),
        "match_mode": match_mode,
        "taxonomy_node_count": len(records),
    }


def build_species_lookup(config: dict) -> dict[str, list[str]]:
    species_map = config.get("evolutionary_species_map", {})
    taxid_to_species: dict[str, list[str]] = defaultdict(list)

    for species_name, taxid in species_map.items():
        taxid_to_species[str(taxid)].append(species_name)

    return {taxid: sorted(species_names) for taxid, species_names in taxid_to_species.items()}


def main() -> None:
    parser = argparse.ArgumentParser(description="Query Ensembl gene trees and infer ancestral taxonomy per gene.")
    parser.add_argument("--species", required=True, choices=["human", "mouse"], help="Species key from config.json")
    parser.add_argument("--gene-set", dest="gene_set", default=None, help="Gene set name to use")
    parser.add_argument("--config", default="config.json", help="Path to the pipeline config file")
    args = parser.parse_args()

    config_path = resolve_path(os.path.dirname(os.path.abspath(__file__)), args.config)
    config = load_config(config_path)
    gene_df, resolved_gene_set = load_gene_set_dataframe(config, args.species, args.gene_set)

    results_dir = resolve_path(config["base_path"], config["results_dir"])
    raw_response_dir = resolve_path(config["base_path"], config.get("raw_response_dir", os.path.join(config["results_dir"], "raw_responses")))
    ensure_directory(results_dir)
    ensure_directory(raw_response_dir)

    lookup_file = os.path.join(results_dir, f"gene_ids_for_gene_tree_{args.species}_{resolved_gene_set}.csv")
    if not os.path.exists(lookup_file):
        print(f"Lookup file not found: {lookup_file}")
        print("Run phase 1 first, or use run_pipeline.sh without --phase2.")
        return

    lookup_df = pd.read_csv(lookup_file)

    found_df = lookup_df[(lookup_df["status"] == "found") & lookup_df["ensembl_id"].notna() & (lookup_df["ensembl_id"].astype(str).str.strip() != "")].copy()
    found_df.drop_duplicates(subset=["ensembl_id"], inplace=True)

    if found_df.empty:
        print("No resolved genes found. Nothing to do.")
        return

    session = get_retry_session(config)
    ancestor_order = config.get("ancestor_taxonomy_order", [])
    taxid_to_species = build_species_lookup(config)
    output_rows = []

    print(f"Querying gene trees for {len(found_df)} genes from {args.species} ({resolved_gene_set})")
    for _, row in found_df.iterrows():
        gene_symbol = row["original_symbol"]
        ensembl_id = str(row["ensembl_id"]).strip()
        response_path = os.path.join(raw_response_dir, f"{args.species}_{resolved_gene_set}_{gene_symbol}.xml")
        result_row = row.to_dict()
        try:
            xml_text = fetch_gene_tree_xml_by_id(session, config, args.species, ensembl_id)
            with open(response_path, "w", encoding="utf-8") as handle:
                handle.write(xml_text)
            tree_summary = summarize_gene_tree(xml_text, ancestor_order)
            ancestor_taxon_id = tree_summary.get("ancestor_taxon_id")
            matched_species_names = taxid_to_species.get(str(ancestor_taxon_id), []) if ancestor_taxon_id is not None else []
            tree_summary["ancestor_species_names"] = "; ".join(matched_species_names) if matched_species_names else None
            tree_summary["ancestor_species_count"] = len(matched_species_names)
            result_row.update(tree_summary)
            result_row["tree_status"] = "found"
            print(f"  {gene_symbol} ({ensembl_id}): {result_row.get('ancestor_taxonomy')}")
        except Exception as exc:
            result_row.update({
                "gene_tree_stable_id": None,
                "ancestor_taxonomy": None,
                "ancestor_taxon_id": None,
                "ancestor_common_name": None,
                "ancestor_rank": None,
                "ancestor_depth": None,
                "ancestor_support": None,
                "ancestor_branch_length": None,
                "ancestor_event_type": None,
                "match_mode": "error",
                "taxonomy_node_count": 0,
                "ancestor_species_names": None,
                "ancestor_species_count": 0,
                "tree_status": f"error: {exc}",
            })
            print(f"  {gene_symbol} ({ensembl_id}): error")
        output_rows.append(result_row)

    output_df = pd.DataFrame(output_rows)
    output_file = os.path.join(results_dir, f"gene_tree_ancestor_records_{args.species}_{resolved_gene_set}.csv")
    output_df.to_csv(output_file, index=False)
    print(f"Saved ancestor records to {output_file}")


if __name__ == "__main__":
    main()
