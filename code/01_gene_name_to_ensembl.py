from __future__ import annotations

import argparse
import os

import pandas as pd
import requests

from pipeline_utils import (
    ensure_directory,
    fetch_json,
    get_retry_session,
    get_species_config,
    load_config,
    load_gene_set_dataframe,
    make_request_headers,
    resolve_path,
)


def lookup_gene(session, config: dict, species_key: str, gene_symbol: str) -> dict:
    species_info = get_species_config(config, species_key)
    base_url = config["api"]["ensembl_rest_base_url"].rstrip("/")
    timeout = int(config["api"].get("request_timeout", 60))
    ensembl_species_name = species_info["ensembl_name"]
    lookup_url = f"{base_url}/lookup/symbol/{ensembl_species_name}/{gene_symbol}"

    headers = make_request_headers("application/json")
    try:
        payload = fetch_json(session, lookup_url, timeout=timeout, headers=headers)
    except requests.exceptions.HTTPError as exc:
        status_code = getattr(exc.response, "status_code", None)
        if status_code in (400, 404):
            payload = None
        else:
            raise
    if payload is None:
        return {
            "ensembl_id": None,
            "status": "not_found",
            "canonical_transcript": None,
            "biotype": None,
        }

    return {
        "ensembl_id": payload.get("id"),
        "status": "found",
        "canonical_transcript": payload.get("canonical_transcript"),
        "biotype": payload.get("biotype"),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Resolve gene symbols to Ensembl IDs via Ensembl web lookups.")
    parser.add_argument("--species", required=True, choices=["human", "mouse"], help="Species key from config.json")
    parser.add_argument("--gene-set", dest="gene_set", default=None, help="Gene set name to use")
    parser.add_argument("--config", default="config.json", help="Path to the pipeline config file")
    args = parser.parse_args()

    config_path = resolve_path(os.path.dirname(os.path.abspath(__file__)), args.config)
    config = load_config(config_path)
    gene_df, resolved_gene_set = load_gene_set_dataframe(config, args.species, args.gene_set)

    results_dir = resolve_path(config["base_path"], config["results_dir"])
    ensure_directory(results_dir)

    session = get_retry_session(config)
    output_rows = []

    print(f"Resolving {len(gene_df)} genes for {args.species} ({resolved_gene_set}) via Ensembl lookup")
    for _, row in gene_df.iterrows():
        gene_symbol = row["original_symbol"]
        lookup_result = lookup_gene(session, config, args.species, gene_symbol)
        output_row = row.to_dict()
        output_row.update(lookup_result)
        output_rows.append(output_row)
        print(f"  {gene_symbol}: {lookup_result['status']}")

    output_df = pd.DataFrame(output_rows)
    output_df["species_label"] = args.species

    output_file = os.path.join(results_dir, f"gene_ids_for_gene_tree_{args.species}_{resolved_gene_set}.csv")
    output_df.to_csv(output_file, index=False)
    print(f"Saved Ensembl lookup table to {output_file}")


if __name__ == "__main__":
    main()
