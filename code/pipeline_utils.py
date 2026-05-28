from __future__ import annotations

import json
import os
import re
from typing import Dict, Iterable, List, Optional, Tuple
from urllib.parse import urlencode
from xml.etree import ElementTree as ET

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


def resolve_path(base_path: str, path: str) -> str:
    if os.path.isabs(path):
        return path
    return os.path.join(base_path, path)


def load_config(config_path: str) -> dict:
    with open(config_path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def ensure_directory(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def get_retry_session(config: dict) -> requests.Session:
    api_config = config.get("api", {})
    session = requests.Session()
    retry = Retry(
        total=int(api_config.get("retry_total", 5)),
        backoff_factor=float(api_config.get("retry_backoff_factor", 1)),
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["HEAD", "GET", "POST"],
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    return session


def get_species_config(config: dict, species_key: str) -> dict:
    species_info = config["target_species_info"].get(species_key)
    if species_info is None:
        raise KeyError(f"Unknown species key: {species_key}")
    return species_info


def get_gene_set_config(config: dict, species_key: str, gene_set_name: Optional[str]) -> Tuple[dict, str]:
    species_info = get_species_config(config, species_key)
    gene_sets = species_info.get("gene_sets", {})
    resolved_gene_set = gene_set_name or species_info.get("default_gene_set")
    if resolved_gene_set is None or resolved_gene_set not in gene_sets:
        raise KeyError(f"Unknown gene set '{gene_set_name}' for species '{species_key}'")
    return gene_sets[resolved_gene_set], resolved_gene_set


def load_gene_set_dataframe(config: dict, species_key: str, gene_set_name: Optional[str]) -> Tuple[pd.DataFrame, str]:
    species_info = get_species_config(config, species_key)
    gene_set_config, resolved_gene_set = get_gene_set_config(config, species_key, gene_set_name)
    input_path = resolve_path(config["base_path"], gene_set_config["path"])

    if gene_set_config.get("has_header", True):
        df = pd.read_csv(input_path, encoding="utf-8-sig")
        id_column = gene_set_config.get("id_column", "Gene name")
        if id_column not in df.columns:
            raise KeyError(f"Column '{id_column}' not found in {input_path}")
        gene_df = df[[id_column]].copy()
        gene_df.rename(columns={id_column: "original_symbol"}, inplace=True)
        for column_name in ("p_val_adj", "avg_log2FC"):
            if column_name in df.columns:
                gene_df[column_name] = pd.to_numeric(df[column_name], errors="coerce")
    else:
        df = pd.read_csv(input_path, header=None, encoding="utf-8-sig")
        id_column = int(gene_set_config.get("id_column", 0))
        gene_df = df[[id_column]].copy()
        gene_df.rename(columns={id_column: "original_symbol"}, inplace=True)

    gene_df["original_symbol"] = gene_df["original_symbol"].astype(str).str.strip()
    gene_df = gene_df[gene_df["original_symbol"] != ""].copy()
    gene_df.drop_duplicates(subset=["original_symbol"], keep="first", inplace=True)
    gene_df.reset_index(drop=True, inplace=True)
    gene_df["species_key"] = species_key
    gene_df["species_name"] = species_info["name"]
    gene_df["gene_set"] = resolved_gene_set
    return gene_df, resolved_gene_set


def make_request_headers(content_type: str) -> dict:
    return {
        "Content-Type": content_type,
        "Accept": content_type,
    }


def fetch_json(session: requests.Session, url: str, timeout: int, headers: Optional[dict] = None) -> Optional[dict]:
    response = session.get(url, headers=headers, timeout=timeout)
    if response.status_code == 404:
        return None
    response.raise_for_status()
    return response.json()


def fetch_text(session: requests.Session, url: str, timeout: int, headers: Optional[dict] = None) -> str:
    response = session.get(url, headers=headers, timeout=timeout)
    response.raise_for_status()
    return response.text


def normalize_label(label: Optional[str]) -> str:
    if label is None:
        return ""
    value = str(label).strip().lower()
    value = value.replace("_", " ")
    value = re.sub(r"\s+", " ", value)
    return value


def label_variants(*labels: Optional[str]) -> List[str]:
    variants: List[str] = []
    for label in labels:
        normalized = normalize_label(label)
        if normalized and normalized not in variants:
            variants.append(normalized)
    return variants


def taxon_rank_map(order_list: Iterable[str]) -> Dict[str, int]:
    order_values = list(order_list)
    return {normalize_label(label): len(order_values) - index for index, label in enumerate(order_values)}


def strip_namespace(tag: str) -> str:
    if "}" in tag:
        return tag.rsplit("}", 1)[1]
    return tag


def parse_int(value: Optional[str]) -> Optional[int]:
    if value is None:
        return None
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return None


def parse_float(value: Optional[str]) -> Optional[float]:
    if value is None:
        return None
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def extract_tree_stable_id(root: ET.Element) -> Optional[str]:
    for element in root.iter():
        if strip_namespace(element.tag) == "property":
            ref_value = element.attrib.get("ref", "")
            if "gene_tree_stable_id" in ref_value:
                return (element.attrib.get("value") or (element.text or "")).strip() or None
    return None


def extract_taxonomy_records(root: ET.Element) -> List[dict]:
    records: List[dict] = []

    def visit(node: ET.Element, depth: int) -> None:
        if strip_namespace(node.tag) != "clade":
            for child in list(node):
                visit(child, depth)
            return

        taxonomy_node = None
        for child in list(node):
            if strip_namespace(child.tag) == "taxonomy":
                taxonomy_node = child
                break

        if taxonomy_node is not None:
            scientific_name = None
            common_name = None
            taxon_id = None
            for child in list(taxonomy_node):
                tag = strip_namespace(child.tag)
                if tag == "scientific_name":
                    scientific_name = (child.text or "").strip() or None
                elif tag == "common_name":
                    common_name = (child.text or "").strip() or None
                elif tag == "id":
                    taxon_id = parse_int(child.text)

            confidence_values = []
            events = []
            branch_length = parse_float(node.attrib.get("branch_length"))
            node_name = None

            for child in list(node):
                tag = strip_namespace(child.tag)
                if tag == "confidence":
                    confidence_values.append({
                        "type": child.attrib.get("type"),
                        "value": parse_float(child.text),
                    })
                elif tag == "events":
                    events.extend((event.text or "").strip() for event in child if (event.text or "").strip())
                elif tag == "name":
                    node_name = (child.text or "").strip() or None

            records.append({
                "scientific_name": scientific_name,
                "common_name": common_name,
                "taxon_id": taxon_id,
                "depth": depth,
                "branch_length": branch_length,
                "node_name": node_name,
                "supports": confidence_values,
                "events": events,
            })

        for child in list(node):
            if strip_namespace(child.tag) == "clade":
                visit(child, depth + 1)

    visit(root, 0)
    return records


def choose_ancestor_record(records: List[dict], rank_map: Dict[str, int]) -> Tuple[Optional[dict], str]:
    best_record = None
    best_rank = None
    best_depth = None
    match_mode = "fallback"

    for record in records:
        variants = label_variants(record.get("scientific_name"), record.get("common_name"))
        matching_ranks = [rank_map[label] for label in variants if label in rank_map]
        if matching_ranks:
            candidate_rank = max(matching_ranks)
            candidate_depth = record.get("depth", 0)
            if (
                best_record is None
                or candidate_rank > best_rank
                or (candidate_rank == best_rank and candidate_depth < best_depth)
            ):
                best_record = record
                best_rank = candidate_rank
                best_depth = candidate_depth
                match_mode = "taxonomy_match"

    if best_record is not None:
        return best_record, match_mode

    if records:
        fallback_record = min(records, key=lambda item: item.get("depth", 0))
        return fallback_record, "fallback_root"

    return None, "no_records"


def extract_support_value(record: dict) -> Optional[float]:
    supports = record.get("supports") or []
    for support in supports:
        value = support.get("value")
        if value is not None:
            return value
    return None


def extract_event_type(record: dict) -> Optional[str]:
    events = record.get("events") or []
    if not events:
        return None
    return ";".join(events)


def apply_numeric_filter(series: pd.Series, operator: str, threshold: float) -> pd.Series:
    if operator == "<":
        return series < threshold
    if operator == "<=":
        return series <= threshold
    if operator == ">":
        return series > threshold
    if operator == ">=":
        return series >= threshold
    if operator == "abs>":
        return series.abs() > threshold
    raise ValueError(f"Unsupported operator: {operator}")


def apply_filters(df: pd.DataFrame, config: dict) -> Tuple[pd.DataFrame, str]:
    filtering = config.get("filtering", {})
    if not filtering.get("enabled", False) or not filtering.get("filters"):
        return df.copy(), "No filtering applied"

    filtered_df = df.copy()
    descriptions: List[str] = []

    for filter_config in filtering.get("filters", []):
        column = filter_config.get("column")
        operator = filter_config.get("operator")
        threshold = filter_config.get("value")
        if column not in filtered_df.columns:
            continue

        numeric_values = pd.to_numeric(filtered_df[column], errors="coerce")
        mask = apply_numeric_filter(numeric_values, operator, float(threshold))
        filtered_df = filtered_df[mask.fillna(False)].copy()

        if operator == "abs>":
            descriptions.append(f"|{column}| > {threshold}")
        else:
            descriptions.append(f"{column} {operator} {threshold}")

    if not descriptions:
        return df.copy(), "No applicable filters"
    return filtered_df, "; ".join(descriptions)
