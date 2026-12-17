#!/usr/bin/env python3
"""Build a public-metadata MIxS crosswalk for the sequencing runs used in sk2bGrow.

The script deliberately maps only fields present in public ENA/SRA records. MIxS
fields absent from public metadata are emitted as MISSING and must be completed by
the authors rather than inferred.
"""
from __future__ import annotations

import argparse
import csv
import re
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ENA_FIELDS = ",".join([
    "run_accession", "sample_accession", "experiment_title", "library_name",
    "library_strategy", "library_source", "library_selection", "library_layout",
    "read_count", "base_count", "scientific_name", "first_public",
    "fastq_ftp", "fastq_md5", "fastq_bytes",
])

WIDE_COLUMNS = [
    "bioproject", "dataset", "assay", "manuscript_sample_id", "run_accession",
    "sample_accession", "secondary_sample_accession", "source_material_id",
    "investigation_type", "scientific_name", "tax_id", "collection_date",
    "geographic_location", "latitude_longitude", "host", "host_body_site",
    "environment_biome", "environment_feature", "environment_material",
    "sequencing_method", "library_strategy", "library_source",
    "library_selection", "library_layout", "read_count", "base_count",
    "first_public", "fastq_ftp", "fastq_md5", "fastq_bytes",
    "mixs_completeness_status", "missing_recommended_fields", "provenance",
]

ZHENG_PICKS = Path(__file__).resolve().parents[1] / "imports/20261003_sk2bgrow_current/benches/zheng2020/picks.tsv"


def http_get(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "sk2bGrow-MIxS-crosswalk/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read()


def ena_runs(project: str) -> list[dict[str, str]]:
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?"
        f"accession={project}&result=read_run&fields={ENA_FIELDS}"
        "&format=tsv&limit=0"
    )
    text = http_get(url).decode()
    reader = csv.DictReader(text.splitlines(), delimiter="\t")
    return list(reader)


def sample_record(accession: str) -> tuple[str, str, dict[str, str], list[str]]:
    text = http_get(f"https://www.ebi.ac.uk/ena/browser/api/xml/{accession}").decode()
    root = ET.fromstring(text)
    sample = root.find("SAMPLE")
    if sample is None:
        raise ValueError(f"No SAMPLE element for {accession}")
    scientific_name = sample.findtext("./SAMPLE_NAME/SCIENTIFIC_NAME", "")
    tax_id = sample.findtext("./SAMPLE_NAME/TAXON_ID", "")
    attrs = {
        attr.findtext("TAG", "").strip(): attr.findtext("VALUE", "").strip()
        for attr in sample.findall("./SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE")
    }
    secondary = sample.findtext("./IDENTIFIERS/SECONDARY_ID", "")
    return scientific_name, tax_id, attrs, [secondary]


def parse_saliva_experiment(title: str) -> tuple[str, str, str] | None:
    m = re.search(r"^(DNBSEQ-T7|Illumina HiSeq 2500) sequencing: (metagenomic seq|2bRAD metagenomic seq) of human saliva: participant (\d+) at (\d+):00$", title)
    if not m:
        return None
    instrument, assay_kind, participant, hour = m.groups()
    assay = "WMS" if assay_kind == "metagenomic seq" else "2bRAD"
    hour_label = f"{int(hour):02d}"
    return assay, participant, hour_label


def selected_records(project: str, records: list[dict[str, str]]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    if project == "PRJNA615952":
        wanted = {}
        with ZHENG_PICKS.open() as handle:
            for row in csv.reader(handle, delimiter="\t"):
                if len(row) >= 2:
                    wanted[row[1]] = row[0]
        for rec in records:
            run = rec["run_accession"]
            if run in wanted:
                rec = dict(rec)
                rec["_dataset"] = "Zheng E. coli growth panel"
                rec["_assay"] = "isolate shotgun"
                rec["_local_id"] = f"zheng_{wanted[run]}"
                out.append(rec)
    elif project == "PRJNA689204":
        labels = {"SRR13371683": "S01", "SRR13371682": "S06", "SRR13371681": "S07"}
        for rec in records:
            if rec["run_accession"] in labels:
                rec = dict(rec)
                rec["_dataset"] = "Sun faecal cohort"
                rec["_assay"] = "shotgun"
                rec["_local_id"] = f"sun_{labels[rec['run_accession']]}"
                out.append(rec)
    elif project == "PRJNA974210":
        for rec in records:
            m = re.search(r"Metagenomic data of MWRBC-([AB][1-5])-MG$", rec["experiment_title"])
            if m:
                rec = dict(rec)
                reactor = m.group(1)
                rec["_dataset"] = "rotating biological contactor"
                rec["_assay"] = "shotgun"
                rec["_local_id"] = f"rbc_{reactor}"
                out.append(rec)
    elif project == "PRJNA1131785":
        for rec in records:
            parsed = parse_saliva_experiment(rec["experiment_title"])
            if parsed:
                assay, participant, hour = parsed
                rec = dict(rec)
                rec["_dataset"] = "matched saliva cohort"
                rec["_assay"] = assay
                rec["_local_id"] = f"saliva_{assay}_{participant}_{hour}"
                out.append(rec)
    else:
        raise ValueError(project)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=Path("analysis/mixs_crosswalk/sra_mixs_crosswalk.tsv"))
    parser.add_argument("--csv-output", type=Path, default=Path("analysis/mixs_crosswalk/sra_mixs_crosswalk.csv"))
    parser.add_argument("--report", type=Path, default=Path("analysis/mixs_crosswalk/validation_report.json"))
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    projects = ["PRJNA615952", "PRJNA689204", "PRJNA974210", "PRJNA1131785"]
    samples: dict[str, dict[str, str]] = {}
    output_rows: list[dict[str, str]] = []
    missing_field_counts: dict[str, int] = {}
    recommended = [
        "environment_biome", "environment_feature", "environment_material",
        "collection_date", "geographic_location", "latitude_longitude",
        "source_material_id", "host_body_site",
    ]

    for project in projects:
        selected = selected_records(project, ena_runs(project))
        if not selected:
            raise RuntimeError(f"No selected ENA records for {project}")
        for rec in selected:
            accession = rec["sample_accession"]
            if accession not in samples:
                name, tax_id, attrs, secondary_ids = sample_record(accession)
                samples[accession] = {
                    "scientific_name": name,
                    "tax_id": tax_id,
                    "secondary_sample_accession": ";".join(x for x in secondary_ids if x),
                    **attrs,
                }
            sample = samples[accession]
            sequencing_method = rec["experiment_title"].split(" sequencing:", 1)[0].strip()
            row = {
                "bioproject": project,
                "dataset": rec["_dataset"],
                "assay": rec["_assay"],
                "manuscript_sample_id": rec["_local_id"],
                "run_accession": rec["run_accession"],
                "sample_accession": accession,
                "secondary_sample_accession": sample.get("secondary_sample_accession", ""),
                "source_material_id": sample.get("source_material_id", "MISSING"),
                "investigation_type": rec.get("library_source", "MISSING"),
                "scientific_name": sample.get("scientific_name", ""),
                "tax_id": sample.get("tax_id", ""),
                "collection_date": sample.get("collection_date", "MISSING"),
                "geographic_location": sample.get("geo_loc_name", "MISSING"),
                "latitude_longitude": sample.get("lat_lon", "MISSING"),
                "host": sample.get("host", "MISSING"),
                "host_body_site": sample.get("isolation_source", sample.get("host_body_site", "MISSING")),
                "environment_biome": sample.get("environment_biome", "MISSING"),
                "environment_feature": sample.get("environment_feature", "MISSING"),
                "environment_material": sample.get("environment_material", "MISSING"),
                "sequencing_method": sequencing_method,
                "library_strategy": rec.get("library_strategy", "MISSING"),
                "library_source": rec.get("library_source", "MISSING"),
                "library_selection": rec.get("library_selection", "MISSING"),
                "library_layout": rec.get("library_layout", "MISSING"),
                "read_count": rec.get("read_count", "MISSING"),
                "base_count": rec.get("base_count", "MISSING"),
                "first_public": rec.get("first_public", "MISSING"),
                "fastq_ftp": rec.get("fastq_ftp", "MISSING"),
                "fastq_md5": rec.get("fastq_md5", "MISSING"),
                "fastq_bytes": rec.get("fastq_bytes", "MISSING"),
                "provenance": f"ENA read_run {rec['run_accession']}; ENA sample {accession}; retrieved 2026-12-17",
            }
            missing = [field for field in recommended if row[field] == "MISSING"]
            row["missing_recommended_fields"] = ";".join(missing)
            row["mixs_completeness_status"] = "MISSING_RECOMMENDED_FIELDS" if missing else "PUBLIC_METADATA_COMPLETE"
            for field in missing:
                missing_field_counts[field] = missing_field_counts.get(field, 0) + 1
            output_rows.append(row)

    output_rows.sort(key=lambda row: (row["dataset"], row["assay"], row["manuscript_sample_id"], row["run_accession"]))
    for output_path, delimiter in ((args.output, "\t"), (args.csv_output, ",")):
        with output_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=WIDE_COLUMNS, delimiter=delimiter)
            writer.writeheader()
            writer.writerows(output_rows)

    import json
    unique_samples = {row["sample_accession"] for row in output_rows}
    report = {
        "generated": "2026-12-17",
        "projects": projects,
        "rows": len(output_rows),
        "unique_samples": len(unique_samples),
        "missing_recommended_field_counts": missing_field_counts,
        "status": "PUBLIC_METADATA_CROSSWALK_GENERATED_NOT_FULL_MIXS",
    }
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(f"wrote {args.output} and {args.csv_output} ({len(output_rows)} rows, {len(unique_samples)} unique samples)")
    print(f"wrote {args.report}")


if __name__ == "__main__":
    main()
