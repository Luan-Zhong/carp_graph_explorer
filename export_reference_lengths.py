#!/usr/bin/env python3

"""Export lengths only for references matched by the CARP output"""

import argparse
import csv
from pathlib import Path

import yaml


DATABASES = {
   "repbase": {
      "config_key": "repbase_library",
      "extension": "",
      "output_name": "repbase_lengths.tsv",
   },
   "our_known_reps": {
      "config_key": "our_known_library",
      "extension": "",
      "output_name": "our_known_reps_lengths.tsv",
   },
   "uniprot": {
      "config_key": "swissprot_library",
      "extension": ".fasta",
      "output_name": "uniprot_lengths.tsv",
   },
   "gb_te": {
      "config_key": "gb_te_library",
      "extension": ".fa",
      "output_name": "gb_te_lengths.tsv",
   },
   "retrovirus": {
      "config_key": "retrovirus_library",
      "extension": ".fasta",
      "output_name": "retrovirus_lengths.tsv",
   },
}


def resolve_database_fasta(
   database: str,
   config: dict,
   config_path: Path,
) -> Path:
   """Resolve one database FASTA using the current Snakefile conventions"""

   configured_value = str(
      config[DATABASES[database]["config_key"]]
   )
   project_dir = config_path.resolve().parent

   # RepBase and our_known_reps contain a complete relative path
   if database in {"repbase", "our_known_reps"}:
      path = Path(configured_value)

      if path.is_absolute():
         return path

      return project_dir / path

   # The other three config values contain only a filename stem
   extension = DATABASES[database]["extension"]
   return project_dir / "lib" / f"{configured_value}{extension}"


def normalize_reference_id(database: str, first_field: str) -> str:
   """Convert one FASTA identifier into the identifier used by Neo4j"""

   if database == "uniprot":
      fields = first_field.split("|")

      if len(fields) < 3 or fields[0] not in {"sp", "tr"}:
         raise ValueError(
            f"[ERROR] Unexpected UniProt identifier: {first_field}"
         )

      return fields[1]

   normalized = first_field.removeprefix("gb|")
   return normalized.removesuffix("|")


def collect_censor_ids(map_path: Path) -> set[str]:
   """Collect reference identifiers from the original CENSOR map"""

   identifiers: set[str] = set()

   with map_path.open(encoding="utf-8") as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         fields = raw_line.split()

         if not fields:
            continue

         if len(fields) != 12:
            raise ValueError(
               f"[ERROR] Expected 12 CENSOR columns at "
               f"{map_path}:{line_number}"
            )

         identifiers.add(fields[3])

   return identifiers


def collect_wublast_subject_ids(
   report_path: Path,
   database: str,
) -> set[str]:
   """Collect hit identifiers from WU-BLAST subject header lines"""

   identifiers: set[str] = set()

   with report_path.open(
      encoding="utf-8",
      errors="replace",
   ) as handle:
      for raw_line in handle:
         if not raw_line.startswith(">"):
            continue

         header = raw_line[1:].strip()

         if not header:
            continue

         first_field = header.split()[0]
         identifiers.add(
            normalize_reference_id(database, first_field)
         )

   return identifiers


def scan_selected_lengths(
   fasta_path: Path,
   database: str,
   wanted_ids: set[str],
) -> dict[str, int]:
   """Scan one FASTA and retain lengths only for requested identifiers"""

   lengths: dict[str, int] = {}
   current_id = ""
   current_length = 0
   keep_record = False

   with fasta_path.open(
      encoding="utf-8",
      errors="replace",
   ) as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         line = raw_line.rstrip("\r\n")

         if not line:
            continue

         if line.startswith(">"):
            # Save the preceding selected record before reading a new header
            if keep_record:
               lengths[current_id] = current_length

            header = line[1:].strip()

            if not header:
               raise ValueError(
                  f"[ERROR] Empty FASTA header at "
                  f"{fasta_path}:{line_number}"
               )

            first_field = header.split()[0]
            current_id = normalize_reference_id(
               database,
               first_field,
            )
            keep_record = current_id in wanted_ids
            current_length = 0
            continue

         if not current_id:
            raise ValueError(
               f"[ERROR] FASTA sequence appears before a header at "
               f"{fasta_path}:{line_number}"
            )

         if keep_record:
            # split removes whitespace without changing sequence characters
            current_length += len("".join(line.split()))

   # The final FASTA record has no following header to trigger its save
   if keep_record:
      lengths[current_id] = current_length

   return lengths


def write_length_table(
   output_path: Path,
   lengths: dict[str, int],
) -> None:
   """Write one selected-reference length table"""

   with output_path.open(
      "w",
      encoding="utf-8",
      newline="",
   ) as handle:
      writer = csv.writer(
         handle,
         delimiter="\t",
         lineterminator="\n",
      )
      writer.writerow(["reference_id", "length"])

      for reference_id in sorted(lengths):
         writer.writerow([reference_id, lengths[reference_id]])


def build_parser() -> argparse.ArgumentParser:
   """Create command-line arguments"""

   parser = argparse.ArgumentParser(
      description=(
         "Export lengths only for references matched by one CARP sample"
      )
   )
   parser.add_argument(
      "--sample-dir",
      required=True,
      type=Path,
      help=(
         "Completed CARP sample directory "
         "such as output/test_input"
      ),
   )
   parser.add_argument(
      "--config",
      required=True,
      type=Path,
      help="Snakemake YAML config used for this CARP run",
   )
   return parser


def main() -> None:
   """Collect matched IDs and export only their sequence lengths"""

   args = build_parser().parse_args()
   sample_dir = args.sample_dir.resolve()
   config_path = args.config.resolve()
   sample = sample_dir.name

   with config_path.open(encoding="utf-8") as handle:
      config = yaml.safe_load(handle)

   if not isinstance(config, dict):
      raise ValueError("[ERROR] Config root must be a YAML mapping")

   required_keys = [
      database_info["config_key"]
      for database_info in DATABASES.values()
   ]
   missing_keys = [
      key
      for key in required_keys
      if key not in config
   ]

   if missing_keys:
      raise ValueError(
         "[ERROR] Config is missing required keys: "
         + ", ".join(missing_keys)
      )

   database_fastas = {
      database: resolve_database_fasta(
         database,
         config,
         config_path,
      )
      for database in DATABASES
   }

   censor_map = (
      sample_dir
      / "05_repeats_in_repbase"
      / f"{sample}_ConsensusSequences.fa.map"
   )
   blast_dir = sample_dir / "07_filter_sequences"
   uniprot_report = blast_dir / f"{sample}_notKnown.fa.spwb"
   gb_te_report = blast_dir / f"{sample}_notKnown.fa.tewb"
   retrovirus_report = blast_dir / f"{sample}_notKnown.fa.ervwb"

   required_paths = [
      censor_map,
      uniprot_report,
      gb_te_report,
      retrovirus_report,
      *database_fastas.values(),
   ]

   for path in required_paths:
      if not path.is_file():
         raise ValueError(
            f"[ERROR] Required input file does not exist: {path}"
         )

   # RepBase and our_known_reps share the original CENSOR result
   censor_ids = collect_censor_ids(censor_map)

   repbase_candidates = scan_selected_lengths(
      database_fastas["repbase"],
      "repbase",
      censor_ids,
   )
   our_known_candidates = scan_selected_lengths(
      database_fastas["our_known_reps"],
      "our_known_reps",
      censor_ids,
   )

   ambiguous_ids = (
      repbase_candidates.keys()
      & our_known_candidates.keys()
   )
   if ambiguous_ids:
      raise ValueError(
         "[ERROR] CENSOR IDs occur in both RepBase and "
         "our_known_reps: "
         + ", ".join(sorted(ambiguous_ids))
      )

   missing_censor_ids = (
      censor_ids
      - repbase_candidates.keys()
      - our_known_candidates.keys()
   )
   if missing_censor_ids:
      raise ValueError(
         "[ERROR] CENSOR IDs were not found in either library: "
         + ", ".join(sorted(missing_censor_ids))
      )

   selected_ids = {
      "repbase": set(repbase_candidates),
      "our_known_reps": set(our_known_candidates),
      "uniprot": collect_wublast_subject_ids(
         uniprot_report,
         "uniprot",
      ),
      "gb_te": collect_wublast_subject_ids(
         gb_te_report,
         "gb_te",
      ),
      "retrovirus": collect_wublast_subject_ids(
         retrovirus_report,
         "retrovirus",
      ),
   }

   selected_lengths = {
      "repbase": repbase_candidates,
      "our_known_reps": our_known_candidates,
   }

   for database in ["uniprot", "gb_te", "retrovirus"]:
      selected_lengths[database] = scan_selected_lengths(
         database_fastas[database],
         database,
         selected_ids[database],
      )

      missing_ids = (
         selected_ids[database]
         - selected_lengths[database].keys()
      )
      if missing_ids:
         raise ValueError(
            f"[ERROR] {database} hit IDs are missing from its FASTA: "
            + ", ".join(sorted(missing_ids))
         )

   output_dir = (
      sample_dir
      / "14_neo4j"
      / "reference_lengths"
   )
   output_dir.mkdir(parents=True, exist_ok=True)

   for database, database_info in DATABASES.items():
      output_path = output_dir / database_info["output_name"]

      write_length_table(
         output_path,
         selected_lengths[database],
      )

      print(
         f"{database}\t"
         f"{len(selected_lengths[database])}\t"
         f"{output_path}"
      )


if __name__ == "__main__":
   main()