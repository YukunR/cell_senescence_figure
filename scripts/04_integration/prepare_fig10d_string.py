"""Convert the saved STRING v12.5 API response into the Fig. 10D edge table."""

import csv
import os
from decimal import Decimal
from pathlib import Path

from prepare_string import candidate_proteins, write_tsv


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def main():
    root = Path(__file__).resolve().parent
    analysis = root / "analysis"
    input_root = Path(os.environ.get("SENESCENCE_INPUT_ROOT", root.parents[1]))
    archived = Path(os.environ.get("SENESCENCE_STRING_INPUT_DIR", input_root / "string"))
    api_files = archived / "fig10_combined" / "STRING_v12.5"
    version, = read_tsv(api_files / "version.tsv")
    if version["string_version"] != "12.5":
        raise ValueError("The response must come from STRING v12.5.")

    nodes = read_tsv(archived / "analysis" / "Fig10D_STRING_nodes.tsv")
    node_map = {row["String_id"]: row for row in nodes}
    candidates = candidate_proteins(analysis)
    fields = ("Accession", "GeneName", "Class")
    actual = {tuple(row[k] for k in fields) for row in nodes}
    expected = {tuple(row[k] for k in fields) for row in candidates}
    if len(node_map) != len(nodes) or actual != expected:
        raise ValueError("The STRING nodes must match the three candidate lists.")

    channels = {
        "neighborhood": "nscore",
        "fusion": "fscore",
        "cooccurence": "pscore",
        "coexpression": "ascore",
        "experimental": "escore",
        "database": "dscore",
        "textmining": "tscore",
        "combined_score": "score",
    }
    edges = {}
    for row in read_tsv(api_files / "network.tsv"):
        start = node_map[row["stringId_A"]]
        end = node_map[row["stringId_B"]]
        if (row["ncbiTaxonId"] != "9606" or row["preferredName_A"] != start["GeneName"]
                or row["preferredName_B"] != end["GeneName"]):
            raise ValueError(f"Unexpected taxon or gene mapping: {row}")
        pair = tuple(sorted((start["Accession"], end["Accession"])))
        scores = {name: int(Decimal(row[column]) * 1000) for name, column in channels.items()}
        if pair[0] == pair[1] or scores["combined_score"] < 400:
            raise ValueError(f"Unexpected self-link or score below 0.4: {row}")
        if pair in edges and edges[pair] != scores:
            raise ValueError(f"Conflicting scores for {pair}")
        edges[pair] = scores
    if not edges:
        raise ValueError("The STRING response contains no edges.")

    rows = ({"From": pair[0], "To": pair[1], **edges[pair]} for pair in sorted(edges))
    write_tsv(analysis / "Fig10D_STRING_nodes.tsv", nodes, tuple(nodes[0]))
    write_tsv(analysis / "Fig10D_STRING_edges.tsv", rows, ("From", "To", *channels))
    print(f"STRING v12.5: {len(nodes)} nodes, {len(edges)} functional associations.")


if __name__ == "__main__":
    main()
