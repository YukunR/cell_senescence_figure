"""Extract the selected network from a versioned public human STRING snapshot."""

import argparse
import csv
import gzip
import os
from pathlib import Path


def selected_proteins(path):
    with path.open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            hits = sum(row[key] == "TRUE" for key in ("Abundance_hit", "Turnover_hit", "Thermal_hit"))
            if row["Metric"] == "Half_life" and hits >= 2:
                yield row


def candidate_proteins(analysis):
    input_root = Path(os.environ.get("SENESCENCE_INPUT_ROOT", analysis.parents[2]))
    archive = input_root / "code" / "CellSenescenceCodeAll" / "CellSenescenceAll" / "res"
    sources = ((archive / "abundance_marker.csv", ",", "Abundance"),
               (analysis / "Fig10B_current_candidates.tsv", "\t", "Turnover"),
               (analysis / "Fig10C_current_candidates.tsv", "\t", "Thermal"))
    candidates = {}
    for path, delimiter, dimension in sources:
        with path.open(encoding="utf-8", newline="") as source:
            for row in csv.DictReader(source, delimiter=delimiter):
                acc = row["Accession"]
                if acc in candidates:
                    raise ValueError(f"Candidate {acc} belongs to more than one dimension.")
                candidates[acc] = {"Accession": acc, "GeneName": row["GeneName"], "Class": dimension}
    return list(candidates.values())


def read_aliases(path, wanted):
    aliases = {key: set() for key in wanted}
    with gzip.open(path, "rt", encoding="utf-8") as source:
        next(source)
        for line in source:
            protein, alias, sources = line.rstrip("\n").split("\t", 2)
            if alias in aliases and "UniProt" in sources:
                aliases[alias].add(protein)
    return aliases


def map_nodes(snapshot, proteins, version):
    by_accession = read_aliases(snapshot / f"9606.protein.aliases.v{version}.txt.gz",
                                {row["Accession"] for row in proteins})
    # STRING 12.0 uses H4-16 as the preferred name for H4C16.
    gene_names = {row["Accession"]: "H4-16" if (row["Accession"], row["GeneName"]) ==
                  ("P62805", "H4C16") else row["GeneName"] for row in proteins}
    gene_ids = {gene: set() for gene in gene_names.values()}
    with gzip.open(snapshot / f"9606.protein.info.v{version}.txt.gz", "rt", encoding="utf-8") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row["preferred_name"] in gene_ids:
                gene_ids[row["preferred_name"]].add(row["#string_protein_id"])
    for row in proteins:
        gene = gene_ids[gene_names[row["Accession"]]]
        acc = by_accession[row["Accession"]]
        candidates = gene & acc or gene or acc
        if len(candidates) != 1:
            raise ValueError(f"STRING mapping for {row['Accession']} is ambiguous or missing: {sorted(candidates)}")
        yield {**row, "String_id": next(iter(candidates))}


def read_network(path, by_string):
    pairs = set()
    with gzip.open(path, "rt", encoding="utf-8") as source:
        columns = next(source).split()
        for line in source:
            first, second, *scores = line.split()
            if first not in by_string or second not in by_string or int(scores[-1]) < 400:
                continue
            pair = tuple(sorted((by_string[first], by_string[second])))
            if pair not in pairs:
                pairs.add(pair)
                yield dict(zip(("From", "To", *columns[2:]), (*pair, *scores)))


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_network(analysis, snapshot, proteins, panel, version):
    nodes = list(map_nodes(snapshot, proteins, version))
    by_string = {row["String_id"]: row["Accession"] for row in nodes}
    if len(by_string) != len(nodes):
        raise ValueError("More than one accession maps to the same STRING network node.")
    path = snapshot / f"9606.protein.links.detailed.v{version}.txt.gz"
    with gzip.open(path, "rt", encoding="utf-8") as source:
        edge_fields = ("From", "To", *next(source).split()[2:])
    edges = list(read_network(path, by_string))
    write_tsv(analysis / f"{panel}_STRING_nodes.tsv", nodes, tuple(nodes[0]))
    write_tsv(analysis / f"{panel}_STRING_edges.tsv", edges, edge_fields)
    print(f"{panel}: mapped {len(nodes)} selected proteins and found {len(edges)} STRING associations.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("string_snapshot", type=Path)
    parser.add_argument("--version", default="12.0", help="Version in the snapshot filenames.")
    parser.add_argument("--skip-fig8f", action="store_true", help="Refresh Fig. 10D only.")
    args = parser.parse_args()
    analysis = Path(__file__).resolve().parent / "analysis"
    if not args.skip_fig8f:
        shared = list(selected_proteins(analysis / "common_eligible_effects.tsv"))
        fields = ("Accession", "GeneName", "Abundance_hit", "Turnover_hit", "Thermal_hit")
        write_network(analysis, args.string_snapshot, [{k: row[k] for k in fields} for row in shared],
                      "Fig8F", args.version)
    write_network(analysis, args.string_snapshot, candidate_proteins(analysis), "Fig10D", args.version)


if __name__ == "__main__":
    main()
