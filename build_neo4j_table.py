#!/usr/bin/env python3

"""Build all Neo4j node and relationship TSV files"""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterator

import yaml


CONSENSUS_COLUMNS = [
   "node_key",
   "id",
   "node_type",
   "seq",
   "krishna_min_length",
   "krishna_pct_id",
   "fam_members",
   "classification",
   "name",
   "desc",
]

REPEAT_COLUMNS = [
   "node_key",
   "id",
   "node_type",
   "assembly",
   "gen_strand",
   "gen_start",
   "gen_end",
   "name",
]

REPBASE_COLUMNS = [
   "node_key",
   "node_type",
   "db",
   "repbase_subfamily",
   "species",
   "repeat_label",
   "root",
   "type",
   "superfamily",
   "family",
   "length",
]

OUR_KNOWN_COLUMNS = [
   "node_key",
   "node_type",
   "db",
   "name",
   "desc",
   "length",
]

UNIPROT_COLUMNS = [
   "node_key",
   "node_type",
   "db",
   "uniprot_accession",
   "uniprot_entry_name",
   "protein_name",
   "species",
   "ncbi_taxonomy_id",
   "gene_name",
   "protein_existence",
   "sequence_version",
   "length",
]

GB_TE_COLUMNS = [
   "node_key",
   "node_type",
   "db",
   "genbank_protein_accession",
   "name",
   "desc",
   "species",
   "length",
]

RETROVIRUS_COLUMNS = [
   "node_key",
   "node_type",
   "db",
   "ncbi_accession",
   "name",
   "desc",
   "length",
]

RELATIONSHIP_COLUMNS = [
   "edge_id",
   "source_node_key",
   "target_node_key",
   "source_label",
   "target_label",
   "edge_type",
   "aligner",
   "flags",
   "q_start",
   "q_stop",
   "s_start",
   "s_stop",
   "alignment_length",
   "score",
   "bitscore",
   "evalue",
   "q_strand",
   "s_strand",
   "identity_pct",
   "orientation",
   "similarity_pct",
   "mm_ts",
   "query_coverage",
   "reference_coverage",
   "alignment_strength",
   "assembly",
   "genomic_gap",
   "source_file",
   "source_line",
   "comparison",
]


def empty_row(columns: list[str]) -> dict[str, str]:
   """Create an empty row with the requested columns"""

   return {column: "" for column in columns}


def write_tsv(
   output_path: Path,
   columns: list[str],
   rows: list[dict[str, str]],
) -> None:
   """Write dictionaries using a fixed TSV column order"""

   with output_path.open(
      "w",
      encoding="utf-8",
      newline="",
   ) as handle:
      writer = csv.DictWriter(
         handle,
         fieldnames=columns,
         delimiter="\t",
         lineterminator="\n",
         extrasaction="raise",
      )
      writer.writeheader()
      writer.writerows(rows)


def resolve_database_fasta(
   database: str,
   config: dict,
   config_path: Path,
) -> Path:
   """Resolve a reference FASTA using current config conventions"""

   project_dir = config_path.resolve().parent

   if database == "repbase":
      value = Path(str(config["repbase_library"]))
   elif database == "our_known_reps":
      value = Path(str(config["our_known_library"]))
   elif database == "uniprot":
      return (
         project_dir
         / "lib"
         / f"{config['swissprot_library']}.fasta"
      )
   elif database == "gb_te":
      return (
         project_dir
         / "lib"
         / f"{config['gb_te_library']}.fa"
      )
   elif database == "retrovirus":
      return (
         project_dir
         / "lib"
         / f"{config['retrovirus_library']}.fasta"
      )
   else:
      raise ValueError(
         f"[ERROR] Unsupported database: {database}"
      )

   if value.is_absolute():
      return value

   return project_dir / value


def normalize_id(database: str, identifier: str) -> str:
   """Normalize one FASTA or alignment identifier"""

   if database == "uniprot":
      fields = identifier.split("|")

      if len(fields) >= 3 and fields[0] in {"sp", "tr"}:
         return fields[1]

      return identifier

   normalized = identifier.removeprefix("gb|")
   return normalized.removesuffix("|")


def read_fasta(
   path: Path,
) -> Iterator[tuple[str, str, str]]:
   """Yield identifier, description, and sequence from one FASTA"""

   record_id = ""
   description = ""
   sequence_parts: list[str] = []

   with path.open(
      encoding="utf-8",
      errors="replace",
   ) as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         line = raw_line.strip()

         if not line:
            continue

         if line.startswith(">"):
            if record_id:
               yield (
                  record_id,
                  description,
                  "".join(sequence_parts),
               )

            header = line[1:].strip()
            fields = header.split(maxsplit=1)
            record_id = fields[0]
            description = fields[1] if len(fields) == 2 else ""
            sequence_parts = []
            continue

         if not record_id:
            raise ValueError(
               f"[ERROR] FASTA sequence appears before a header at "
               f"{path}:{line_number}"
            )

         sequence_parts.append("".join(line.split()))

   if record_id:
      yield record_id, description, "".join(sequence_parts)


def read_lengths(path: Path) -> dict[str, int]:
   """Read one selected-reference length table"""

   lengths: dict[str, int] = {}

   with path.open(encoding="utf-8", newline="") as handle:
      reader = csv.DictReader(handle, delimiter="\t")

      if reader.fieldnames != ["reference_id", "length"]:
         raise ValueError(
            f"[ERROR] Unexpected length table header: {path}"
         )

      for row in reader:
         reference_id = row["reference_id"].strip()

         if reference_id in lengths:
            raise ValueError(
               f"[ERROR] Duplicate reference ID in {path}: "
               f"{reference_id}"
            )

         lengths[reference_id] = int(row["length"])

   return lengths


def read_selected_headers(
   path: Path,
   database: str,
   wanted_ids: set[str],
) -> dict[str, str]:
   """Read only selected FASTA headers from a large database"""

   headers: dict[str, str] = {}

   with path.open(
      encoding="utf-8",
      errors="replace",
   ) as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         if not raw_line.startswith(">"):
            continue

         header = raw_line[1:].rstrip("\r\n")
         first_field = header.split()[0]
         reference_id = normalize_id(database, first_field)

         if reference_id not in wanted_ids:
            continue

         if reference_id in headers:
            raise ValueError(
               f"[ERROR] Duplicate FASTA ID at "
               f"{path}:{line_number}: {reference_id}"
            )

         headers[reference_id] = header

   missing_ids = wanted_ids - headers.keys()

   if missing_ids:
      raise ValueError(
         f"[ERROR] Selected IDs are missing from {path}: "
         + ", ".join(sorted(missing_ids))
      )

   return headers


def read_classification_ids(path: Path) -> set[str]:
   """Read Consensus IDs from known.txt or partial.txt"""

   identifiers: set[str] = set()

   with path.open(encoding="utf-8") as handle:
      for raw_line in handle:
         line = raw_line.strip()

         if not line or line == "Sequence MappedTo":
            continue

         identifiers.add(line.split()[0])

   return identifiers


def read_repbase_classes(path: Path) -> dict[str, list[str]]:
   """Read explicit RepBase hierarchy levels"""

   classes: dict[str, list[str]] = {}

   with path.open(encoding="utf-8", newline="") as handle:
      reader = csv.DictReader(handle, delimiter="\t")

      required_columns = {"Repeat_label", "Full_path"}

      if (
         reader.fieldnames is None
         or not required_columns.issubset(reader.fieldnames)
      ):
         raise ValueError(
            f"[ERROR] Invalid RepBase class table: {path}"
         )

      for row in reader:
         repeat_label = row["Repeat_label"].strip()
         levels = [
            level.strip()
            for level in row["Full_path"].split(" > ")
            if level.strip()
         ]

         if len(levels) > 4:
            raise ValueError(
               f"[ERROR] RepBase path has more than four levels: "
               f"{row['Full_path']}"
            )

         classes[repeat_label] = levels

   return classes


def calculate_coverage(
   start: int,
   stop: int,
   sequence_length: int,
) -> float:
   """Calculate coordinate coverage as a percentage"""

   if sequence_length <= 0:
      raise ValueError("[ERROR] Sequence length must be positive")

   covered_length = abs(stop - start) + 1
   return 100.0 * covered_length / sequence_length


def calculate_alignment_strength(
   identity_pct: float | None,
   query_coverage: float | None,
   reference_coverage: float | None,
) -> float | None:
   """Calculate strength only when all three measurements exist"""

   if (
      identity_pct is None
      or query_coverage is None
      or reference_coverage is None
   ):
      return None

   identity_fraction = identity_pct / 100.0
   query_fraction = query_coverage / 100.0
   reference_fraction = reference_coverage / 100.0

   return identity_fraction * min(
      query_fraction,
      reference_fraction,
   )


def format_number(value: float | None) -> str:
   """Format a number or return an empty TSV field"""

   if value is None:
      return ""

   return f"{value:.10g}"


def new_relationship(
   edge_id: str,
   source_key: str,
   target_key: str,
   source_label: str,
   target_label: str,
   edge_type: str,
) -> dict[str, str]:
   """Create the common part of one relationship row"""

   row = empty_row(RELATIONSHIP_COLUMNS)
   row.update(
      {
         "edge_id": edge_id,
         "source_node_key": source_key,
         "target_node_key": target_key,
         "source_label": source_label,
         "target_label": target_label,
         "edge_type": edge_type,
      }
   )
   return row


def read_wublast_report(
   path: Path,
) -> list[dict[str, object]]:
   """Parse HSPs from the original human-readable WU-BLAST report"""

   hits: list[dict[str, object]] = []
   query_id = ""
   subject_header = ""
   reading_subject_header = False
   current_hit: dict[str, object] | None = None

   def finish_hit() -> None:
      """Save one completed HSP"""

      nonlocal current_hit

      if current_hit is None:
         return

      required = [
         "query_id",
         "subject_header",
         "score",
         "bitscore",
         "evalue",
         "identity_numerator",
         "identity_denominator",
         "q_positions",
         "s_positions",
      ]
      missing = [
         field
         for field in required
         if not current_hit.get(field)
      ]

      if missing:
         raise ValueError(
            f"[ERROR] Incomplete WU-BLAST HSP in {path}: "
            + ", ".join(missing)
         )

      hits.append(current_hit)
      current_hit = None

   with path.open(
      encoding="utf-8",
      errors="replace",
   ) as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         line = raw_line.rstrip("\r\n")

         if line.startswith("Query="):
            finish_hit()
            query_id = line.removeprefix("Query=").strip().split()[0]
            continue

         if line.startswith(">"):
            finish_hit()
            subject_header = line[1:].strip()
            reading_subject_header = True
            continue

         if reading_subject_header:
            if re.search(r"\bLength\s*=", line):
               reading_subject_header = False
            elif line.strip():
               subject_header += " " + line.strip()

         score_match = re.match(
            r"^\s*Score\s*=\s*([0-9.eE+-]+)\s*"
            r"\(([0-9.eE+-]+)\s+bits\),\s*"
            r"Expect\s*=\s*([^,\s]+)",
            line,
         )

         if score_match:
            finish_hit()
            evalue = score_match.group(3)

            if evalue.lower().startswith("e"):
               evalue = "1" + evalue

            current_hit = {
               "query_id": query_id,
               "subject_header": subject_header,
               "score": score_match.group(1),
               "bitscore": score_match.group(2),
               "evalue": evalue,
               "identity_numerator": 0,
               "identity_denominator": 0,
               "q_positions": [],
               "s_positions": [],
               "q_strand": "",
               "s_strand": "",
               "source_line": line_number,
            }
            continue

         if current_hit is None:
            continue

         identity_match = re.match(
            r"^\s*Identities\s*=\s*(\d+)/(\d+).*?"
            r"Frame\s*=\s*([+-]\d+)"
            r"(?:\s*/\s*([+-]\d+))?",
            line,
         )

         if identity_match:
            current_hit["identity_numerator"] = int(
               identity_match.group(1)
            )
            current_hit["identity_denominator"] = int(
               identity_match.group(2)
            )
            current_hit["q_strand"] = identity_match.group(3)[0]

            if identity_match.group(4):
               current_hit["s_strand"] = (
                  identity_match.group(4)[0]
               )

            continue

         query_match = re.match(
            r"^Query:\s+(\d+)\s+\S+\s+(\d+)\s*$",
            line,
         )
         if query_match:
            current_hit["q_positions"].extend(
               [
                  int(query_match.group(1)),
                  int(query_match.group(2)),
               ]
            )
            continue

         subject_match = re.match(
            r"^Sbjct:\s+(\d+)\s+\S+\s+(\d+)\s*$",
            line,
         )
         if subject_match:
            current_hit["s_positions"].extend(
               [
                  int(subject_match.group(1)),
                  int(subject_match.group(2)),
               ]
            )

   finish_hit()
   return hits


def read_mformat3(path: Path) -> list[dict[str, str]]:
   """Read the named 22-column WU-BLAST mformat=3 output"""

   if path.stat().st_size == 0:
      return []

   records: list[dict[str, str]] = []
   field_names: list[str] | None = None

   required_fields = {
      "qid",
      "sid",
      "E",
      "Sprime",
      "S",
      "alignlen",
      "pcident",
      "qframe",
      "qstart",
      "qend",
      "sframe",
      "sstart",
      "send",
   }

   with path.open(encoding="utf-8") as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         line = raw_line.rstrip("\r\n")

         if line.startswith("# Fields:"):
            field_names = (
               line.removeprefix("# Fields:")
               .strip()
               .split("\t")
            )
            missing_fields = required_fields - set(field_names)

            if missing_fields:
               raise ValueError(
                  f"[ERROR] Missing WU-BLAST fields in {path}: "
                  + ", ".join(sorted(missing_fields))
               )

            continue

         if not line or line.startswith("#"):
            continue

         if field_names is None:
            raise ValueError(
               f"[ERROR] WU-BLAST row occurs before # Fields at "
               f"{path}:{line_number}"
            )

         values = line.split("\t")

         if len(values) != len(field_names):
            raise ValueError(
               f"[ERROR] Expected {len(field_names)} columns at "
               f"{path}:{line_number}, found {len(values)}"
            )

         record = dict(zip(field_names, values))
         record["source_line"] = str(line_number)
         records.append(record)

   if field_names is None:
      raise ValueError(
         f"[ERROR] Missing # Fields header in {path}"
      )

   return records


def add_censor_edges(
   relationships: list[dict[str, str]],
   map_path: Path,
   source_index: dict[str, str],
   target_index: dict[str, str],
   source_label: str,
   target_label: str,
   source_database: str,
   target_database: str,
   comparison: str,
   flags: str,
) -> None:
   """Append CENSOR relationships from one map file"""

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

         query_id = normalize_id(source_database, fields[0])
         target_id = normalize_id(target_database, fields[3])

         if query_id not in source_index:
            raise ValueError(
               f"[ERROR] Unknown CENSOR query ID: {query_id}"
            )

         if target_id not in target_index:
            raise ValueError(
               f"[ERROR] Unknown CENSOR target ID: {target_id}"
            )

         identity_pct = float(fields[7]) * 100.0
         query_coverage = float(fields[10])
         reference_coverage = float(fields[11])
         strength = calculate_alignment_strength(
            identity_pct,
            query_coverage,
            reference_coverage,
         )

         row = new_relationship(
            edge_id=(
               f"CENSOR:{comparison}:{line_number}:"
               f"{query_id}:{target_id}"
            ),
            source_key=source_index[query_id],
            target_key=target_index[target_id],
            source_label=source_label,
            target_label=target_label,
            edge_type="CENSOR",
         )
         row.update(
            {
               "aligner": "CENSOR",
               "flags": flags,
               "q_start": fields[1],
               "q_stop": fields[2],
               "s_start": fields[4],
               "s_stop": fields[5],
               "orientation": fields[6],
               "identity_pct": format_number(identity_pct),
               "similarity_pct": format_number(identity_pct),
               "mm_ts": fields[8],
               "score": fields[9],
               "query_coverage": fields[10],
               "reference_coverage": fields[11],
               "alignment_strength": format_number(strength),
               "source_file": str(map_path),
               "source_line": str(line_number),
               "comparison": comparison,
            }
         )
         relationships.append(row)


def add_mformat_edges(
   relationships: list[dict[str, str]],
   report_path: Path,
   source_index: dict[str, str],
   target_index: dict[str, str],
   source_lengths: dict[str, int],
   target_lengths: dict[str, int],
   source_database: str,
   target_database: str,
   source_label: str,
   target_label: str,
   edge_type: str,
   comparison: str,
   flags: str,
) -> None:
   """Append relationships from one WU-BLAST mformat=3 file"""

   for record in read_mformat3(report_path):
      query_id = normalize_id(source_database, record["qid"])
      target_id = normalize_id(target_database, record["sid"])

      # Remove only self alignment and retain reciprocal directions
      if (
         source_database == "consensus"
         and target_database == "consensus"
         and query_id == target_id
      ):
         continue

      # Keep every non-self alignment reported by WU-BLAST
      identity_pct = float(record["pcident"])
      alignment_length = int(record["alignlen"])

      if query_id not in source_index:
         raise ValueError(
            f"[ERROR] Unknown WU-BLAST query ID: {query_id}"
         )

      if target_id not in target_index:
         raise ValueError(
            f"[ERROR] Unknown WU-BLAST target ID: {target_id}"
         )

      q_start = int(record["qstart"])
      q_stop = int(record["qend"])
      s_start = int(record["sstart"])
      s_stop = int(record["send"])

      query_coverage = calculate_coverage(
         q_start,
         q_stop,
         source_lengths[query_id],
      )
      reference_coverage = calculate_coverage(
         s_start,
         s_stop,
         target_lengths[target_id],
      )
      strength = calculate_alignment_strength(
         identity_pct,
         query_coverage,
         reference_coverage,
      )

      row = new_relationship(
         edge_id=(
            f"{edge_type}:{comparison}:{record['source_line']}:"
            f"{query_id}:{target_id}"
         ),
         source_key=source_index[query_id],
         target_key=target_index[target_id],
         source_label=source_label,
         target_label=target_label,
         edge_type=edge_type,
      )

      query_strand = ""
      subject_strand = ""

      if edge_type in {"BLASTN", "BLASTX", "TBLASTX"}:
         query_strand = record["qframe"][0]

      if edge_type in {"BLASTN", "TBLASTX"}:
         subject_strand = record["sframe"][0]

      row.update(
         {
            "aligner": f"WU-BLAST {edge_type}",
            "flags": flags,
            "q_start": str(min(q_start, q_stop)),
            "q_stop": str(max(q_start, q_stop)),
            "s_start": str(min(s_start, s_stop)),
            "s_stop": str(max(s_start, s_stop)),
            "alignment_length": str(alignment_length),
            "score": record["S"],
            "bitscore": record["Sprime"],
            "evalue": record["E"],
            "q_strand": query_strand,
            "s_strand": subject_strand,
            "identity_pct": format_number(identity_pct),
            "query_coverage": format_number(query_coverage),
            "reference_coverage": format_number(
               reference_coverage
            ),
            "alignment_strength": format_number(strength),
            "source_file": str(report_path),
            "source_line": record["source_line"],
            "comparison": comparison,
         }
      )
      relationships.append(row)


def build_parser() -> argparse.ArgumentParser:
   """Create command-line arguments"""

   parser = argparse.ArgumentParser(
      description="Build complete Neo4j node and relationship tables"
   )
   parser.add_argument(
      "--sample-dir",
      required=True,
      type=Path,
      help="Completed CARP sample directory",
   )
   parser.add_argument(
      "--config",
      required=True,
      type=Path,
      help="Snakemake YAML config used for this sample",
   )
   parser.add_argument(
      "--output-dir",
      required=True,
      type=Path,
      help="Directory receiving the Neo4j TSV files",
   )
   return parser


def main() -> None:
   """Build every node and relationship table"""

   args = build_parser().parse_args()
   sample_dir = args.sample_dir.resolve()
   config_path = args.config.resolve()
   output_dir = args.output_dir.resolve()
   sample = sample_dir.name

   with config_path.open(encoding="utf-8") as handle:
      config = yaml.safe_load(handle)

   if not isinstance(config, dict):
      raise ValueError("[ERROR] Config root must be a YAML mapping")

   required_keys = [
      "repbase_library",
      "our_known_library",
      "swissprot_library",
      "gb_te_library",
      "retrovirus_library",
      "max_threads",
      "krishna_filter_identity",
      "krishna_filter_length",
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

   output_dir.mkdir(parents=True, exist_ok=True)

   length_dir = output_dir / "reference_lengths"
   cross_dir = output_dir / "cross_alignment"

   database_names = [
      "repbase",
      "our_known_reps",
      "uniprot",
      "gb_te",
      "retrovirus",
   ]
   length_filenames = {
      "repbase": "repbase_lengths.tsv",
      "our_known_reps": "our_known_reps_lengths.tsv",
      "uniprot": "uniprot_lengths.tsv",
      "gb_te": "gb_te_lengths.tsv",
      "retrovirus": "retrovirus_lengths.tsv",
   }

   lengths = {
      database: read_lengths(
         length_dir / length_filenames[database]
      )
      for database in database_names
   }
   fasta_paths = {
      database: resolve_database_fasta(
         database,
         config,
         config_path,
      )
      for database in database_names
   }
   headers = {
      database: read_selected_headers(
         fasta_paths[database],
         database,
         set(lengths[database]),
      )
      for database in database_names
   }

   class_path = (
      config_path.parent
      / "src"
      / "repbase_repeat_classes.tsv"
   )
   repbase_classes = read_repbase_classes(class_path)

   consensus_path = (
      sample_dir
      / "04_finalize_consensus"
      / f"{sample}_ConsensusSequences.fa"
   )
   known_path = (
      sample_dir
      / "06_classify_consensus"
      / f"{sample}_known.txt"
   )
   partial_path = (
      sample_dir
      / "06_classify_consensus"
      / f"{sample}_partial.txt"
   )
   igor_path = (
      sample_dir
      / "03_seqer"
      / f"{sample}_krishna.igor.gff"
   )
   original_censor_map = (
      sample_dir
      / "05_repeats_in_repbase"
      / f"{sample}_ConsensusSequences.fa.map"
   )

   known_ids = read_classification_ids(known_path)
   partial_ids = read_classification_ids(partial_path)

   consensus_rows: list[dict[str, str]] = []
   repeat_rows: list[dict[str, str]] = []
   relationships: list[dict[str, str]] = []
   consensus_index: dict[str, str] = {}
   consensus_lengths: dict[str, int] = {}

   minimum_identity = (
      float(config["krishna_filter_identity"]) * 100.0
   )
   minimum_length = int(config["krishna_filter_length"])
   threads = int(config["max_threads"])

   for consensus_id, description, sequence in read_fasta(
      consensus_path
   ):
      member_match = re.search(
         r"\((\d+) members?\b",
         description,
      )

      if not member_match:
         raise ValueError(
            f"[ERROR] Consensus header lacks member count: "
            f"{consensus_id}"
         )

      if consensus_id in known_ids:
         classification = "known"
      elif consensus_id in partial_ids:
         classification = "partial"
      else:
         classification = "unknown"

      node_key = f"Consensus:{sample}:{consensus_id}"
      consensus_index[consensus_id] = node_key
      consensus_lengths[consensus_id] = len(sequence)

      consensus_rows.append(
         {
            "node_key": node_key,
            "id": consensus_id,
            "node_type": "Consensus",
            "seq": sequence,
            "krishna_min_length": str(minimum_length),
            "krishna_pct_id": format_number(minimum_identity),
            "fam_members": member_match.group(1),
            "classification": classification,
            "name": consensus_id,
            "desc": description,
         }
      )

   database_rows: dict[str, list[dict[str, str]]] = {
      database: []
      for database in database_names
   }
   database_indexes: dict[str, dict[str, str]] = {
      database: {}
      for database in database_names
   }

   for reference_id, length in lengths["repbase"].items():
      header_fields = headers["repbase"][reference_id].split("\t")
      repeat_label = (
         header_fields[1].strip()
         if len(header_fields) >= 2
         else ""
      )
      species = (
         header_fields[2].strip()
         if len(header_fields) >= 3
         else ""
      )
      levels = repbase_classes.get(repeat_label, [])
      node_key = f"DatabaseMatch:RepBase:{reference_id}"
      database_indexes["repbase"][reference_id] = node_key

      row = empty_row(REPBASE_COLUMNS)
      row.update(
         {
            "node_key": node_key,
            "node_type": "DatabaseMatch",
            "db": "RepBase",
            "repbase_subfamily": reference_id,
            "species": species,
            "repeat_label": repeat_label,
            "root": levels[0] if len(levels) >= 1 else "",
            "type": levels[1] if len(levels) >= 2 else "",
            "superfamily": levels[2] if len(levels) >= 3 else "",
            "family": levels[3] if len(levels) >= 4 else "",
            "length": str(length),
         }
      )
      database_rows["repbase"].append(row)

   for reference_id, length in lengths["our_known_reps"].items():
      header = headers["our_known_reps"][reference_id]
      node_key = (
         f"DatabaseMatch:our_known_reps:{reference_id}"
      )
      database_indexes["our_known_reps"][reference_id] = node_key
      database_rows["our_known_reps"].append(
         {
            "node_key": node_key,
            "node_type": "DatabaseMatch",
            "db": "our_known_reps",
            "name": header,
            "desc": header,
            "length": str(length),
         }
      )

   for accession, length in lengths["uniprot"].items():
      header = headers["uniprot"][accession]
      first_field, separator, remaining = header.partition(" ")

      if not separator:
         raise ValueError(
            f"[ERROR] UniProt header lacks description: {header}"
         )

      id_fields = first_field.split("|")
      entry_name = id_fields[2]
      protein_name = re.split(
         r"\s+OS=",
         remaining,
         maxsplit=1,
      )[0].strip()

      def match_value(pattern: str) -> str:
         """Return the first regular-expression group or an empty value"""

         match = re.search(pattern, remaining)
         return match.group(1).strip() if match else ""

      node_key = f"DatabaseMatch:UniProt:{accession}"
      database_indexes["uniprot"][accession] = node_key
      database_rows["uniprot"].append(
         {
            "node_key": node_key,
            "node_type": "DatabaseMatch",
            "db": "UniProt",
            "uniprot_accession": accession,
            "uniprot_entry_name": entry_name,
            "protein_name": protein_name,
            "species": match_value(r"\bOS=(.*?)\s+OX="),
            "ncbi_taxonomy_id": match_value(r"\bOX=(\d+)"),
            "gene_name": match_value(r"\bGN=(\S+)"),
            "protein_existence": match_value(r"\bPE=(\d+)"),
            "sequence_version": match_value(r"\bSV=(\d+)"),
            "length": str(length),
         }
      )

   for accession, length in lengths["gb_te"].items():
      header = headers["gb_te"][accession]
      _, _, description = header.partition(" ")
      species = ""
      species_match = re.search(
         r"\[([^][]+)\]\s*$",
         description,
      )

      if species_match:
         species = species_match.group(1).strip()
         description = description[
            :species_match.start()
         ].strip()

      node_key = f"DatabaseMatch:GB_TE:{accession}"
      database_indexes["gb_te"][accession] = node_key
      database_rows["gb_te"].append(
         {
            "node_key": node_key,
            "node_type": "DatabaseMatch",
            "db": "GB_TE",
            "genbank_protein_accession": accession,
            "name": accession,
            "desc": description,
            "species": species,
            "length": str(length),
         }
      )

   for accession, length in lengths["retrovirus"].items():
      header = headers["retrovirus"][accession]
      _, _, description = header.partition(" ")
      node_key = f"DatabaseMatch:retrovirus:{accession}"
      database_indexes["retrovirus"][accession] = node_key
      database_rows["retrovirus"].append(
         {
            "node_key": node_key,
            "node_type": "DatabaseMatch",
            "db": "retrovirus",
            "ncbi_accession": accession,
            "name": accession,
            "desc": description.lstrip("| ").strip(),
            "length": str(length),
         }
      )

   repeats_by_assembly: dict[
      str,
      list[dict[str, str]],
   ] = defaultdict(list)

   with igor_path.open(encoding="utf-8") as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         fields = raw_line.rstrip("\r\n").split("\t")

         if fields == [""]:
            continue

         if len(fields) != 9:
            raise ValueError(
               f"[ERROR] Expected 9 GFF columns at "
               f"{igor_path}:{line_number}"
            )

         family_match = re.fullmatch(
            r"Family\s+(\d+)",
            fields[8],
         )
         if not family_match:
            raise ValueError(
               f"[ERROR] Unexpected Igor family field at "
               f"{igor_path}:{line_number}"
            )

         family_stem = (
            f"family{int(family_match.group(1)):06d}"
         )
         consensus_id = f"{family_stem}_consensus"

         if consensus_id not in consensus_index:
            continue

         assembly = fields[0]
         gen_start = fields[3]
         gen_end = fields[4]
         gen_strand = fields[6]
         repeat_id = (
            f"{family_stem}|{assembly}|"
            f"{gen_start}|{gen_end}|{gen_strand}"
         )
         repeat_key = f"Repeat:{sample}:{repeat_id}"

         repeat_row = {
            "node_key": repeat_key,
            "id": repeat_id,
            "node_type": "Repeat",
            "assembly": assembly,
            "gen_strand": gen_strand,
            "gen_start": gen_start,
            "gen_end": gen_end,
            "name": repeat_id,
         }
         repeat_rows.append(repeat_row)
         repeats_by_assembly[assembly].append(repeat_row)

         row = new_relationship(
            edge_id=(
               f"IGOR:{sample}:{repeat_id}:{consensus_id}"
            ),
            source_key=repeat_key,
            target_key=consensus_index[consensus_id],
            source_label="Repeat",
            target_label="Consensus",
            edge_type="IGOR",
         )
         row.update(
            {
               "aligner": "Igor",
               "source_file": str(igor_path),
               "source_line": str(line_number),
               "comparison": "repeat_vs_consensus",
            }
         )
         relationships.append(row)

   # Build one independent coordinate chain for each assembly
   for assembly, assembly_repeats in repeats_by_assembly.items():
      sorted_repeats = sorted(
         assembly_repeats,
         key=lambda row: (
            int(row["gen_start"]),
            int(row["gen_end"]),
            row["node_key"],
         ),
      )

      for current_repeat, next_repeat in zip(
         sorted_repeats,
         sorted_repeats[1:],
      ):
         genomic_gap = (
            int(next_repeat["gen_start"])
            - int(current_repeat["gen_end"])
            - 1
         )
         row = new_relationship(
            edge_id=(
               f"NEXT_REPEAT:{sample}:{assembly}:"
               f"{current_repeat['id']}:{next_repeat['id']}"
            ),
            source_key=current_repeat["node_key"],
            target_key=next_repeat["node_key"],
            source_label="Repeat",
            target_label="Repeat",
            edge_type="NEXT_REPEAT",
         )
         row.update(
            {
               "assembly": assembly,
               "genomic_gap": str(genomic_gap),
               "comparison": "genomic_order",
            }
         )
         relationships.append(row)

   # The original CENSOR map may target either nucleotide library
   with original_censor_map.open(encoding="utf-8") as handle:
      for line_number, raw_line in enumerate(handle, start=1):
         fields = raw_line.split()

         if not fields:
            continue

         reference_id = fields[3]

         if reference_id in database_indexes["repbase"]:
            target_database = "repbase"
         elif reference_id in database_indexes["our_known_reps"]:
            target_database = "our_known_reps"
         else:
            raise ValueError(
               f"[ERROR] Unknown original CENSOR reference: "
               f"{reference_id}"
            )

         temporary_path = output_dir / ".original_censor_row.tmp"

         # Parse this record directly to preserve its original line number
         identity_pct = float(fields[7]) * 100.0
         query_coverage = float(fields[10])
         reference_coverage = float(fields[11])
         strength = calculate_alignment_strength(
            identity_pct,
            query_coverage,
            reference_coverage,
         )
         consensus_id = fields[0]

         row = new_relationship(
            edge_id=(
               f"CENSOR:consensus_vs_reference:{line_number}:"
               f"{consensus_id}:{reference_id}"
            ),
            source_key=consensus_index[consensus_id],
            target_key=(
               database_indexes[target_database][reference_id]
            ),
            source_label="Consensus",
            target_label="DatabaseMatch",
            edge_type="CENSOR",
         )
         row.update(
            {
               "aligner": "CENSOR",
               "flags": f"-bprm cpus={threads}",
               "q_start": fields[1],
               "q_stop": fields[2],
               "s_start": fields[4],
               "s_stop": fields[5],
               "orientation": fields[6],
               "identity_pct": format_number(identity_pct),
               "similarity_pct": format_number(identity_pct),
               "mm_ts": fields[8],
               "score": fields[9],
               "query_coverage": fields[10],
               "reference_coverage": fields[11],
               "alignment_strength": format_number(strength),
               "source_file": str(original_censor_map),
               "source_line": str(line_number),
               "comparison": "consensus_vs_reference",
            }
         )
         relationships.append(row)

   # Parse original human-readable WU-BLAST reports
   original_wu_specs = [
      (
         sample_dir / "07_filter_sequences"
         / f"{sample}_notKnown.fa.spwb",
         "uniprot",
         "BLASTX",
      ),
      (
         sample_dir / "07_filter_sequences"
         / f"{sample}_notKnown.fa.tewb",
         "gb_te",
         "BLASTX",
      ),
      (
         sample_dir / "07_filter_sequences"
         / f"{sample}_notKnown.fa.ervwb",
         "retrovirus",
         "TBLASTX",
      ),
   ]

   original_flags = (
      f"-gspmax=1 -E 0.00001 -B 1 -V 1 "
      f"-cpus={threads}"
   )

   for report_path, target_database, edge_type in original_wu_specs:
      for hit_number, hit in enumerate(
         read_wublast_report(report_path),
         start=1,
      ):
         consensus_id = str(hit["query_id"])
         subject_header = str(hit["subject_header"])
         subject_id = normalize_id(
            target_database,
            subject_header.split()[0],
         )

         q_positions = list(hit["q_positions"])
         s_positions = list(hit["s_positions"])
         q_start = min(q_positions)
         q_stop = max(q_positions)
         s_start = min(s_positions)
         s_stop = max(s_positions)

         denominator = int(hit["identity_denominator"])
         identity_pct = (
            100.0
            * int(hit["identity_numerator"])
            / denominator
         )
         query_coverage = calculate_coverage(
            q_start,
            q_stop,
            consensus_lengths[consensus_id],
         )
         reference_coverage = calculate_coverage(
            s_start,
            s_stop,
            lengths[target_database][subject_id],
         )
         strength = calculate_alignment_strength(
            identity_pct,
            query_coverage,
            reference_coverage,
         )

         row = new_relationship(
            edge_id=(
               f"{edge_type}:original:{target_database}:"
               f"{hit_number}:{consensus_id}:{subject_id}"
            ),
            source_key=consensus_index[consensus_id],
            target_key=(
               database_indexes[target_database][subject_id]
            ),
            source_label="Consensus",
            target_label="DatabaseMatch",
            edge_type=edge_type,
         )
         row.update(
            {
               "aligner": f"WU-BLAST {edge_type}",
               "flags": original_flags,
               "q_start": str(q_start),
               "q_stop": str(q_stop),
               "s_start": str(s_start),
               "s_stop": str(s_stop),
               "alignment_length": str(denominator),
               "score": str(hit["score"]),
               "bitscore": str(hit["bitscore"]),
               "evalue": str(hit["evalue"]),
               "q_strand": str(hit["q_strand"]),
               "s_strand": str(hit["s_strand"]),
               "identity_pct": format_number(identity_pct),
               "query_coverage": format_number(query_coverage),
               "reference_coverage": format_number(
                  reference_coverage
               ),
               "alignment_strength": format_number(strength),
               "source_file": str(report_path),
               "source_line": str(hit["source_line"]),
               "comparison": (
                  f"consensus_vs_{target_database}"
               ),
            }
         )
         relationships.append(row)

   # Append the three nucleotide-to-nucleotide cross comparisons
   censor_specs = [
      (
         "retrovirus_vs_repbase.censor.map",
         "retrovirus",
         "repbase",
      ),
      (
         "our_known_reps_vs_repbase.censor.map",
         "our_known_reps",
         "repbase",
      ),
      (
         "retrovirus_vs_our_known_reps.censor.map",
         "retrovirus",
         "our_known_reps",
      ),
   ]

   for filename, source_database, target_database in censor_specs:
      add_censor_edges(
         relationships=relationships,
         map_path=cross_dir / filename,
         source_index=database_indexes[source_database],
         target_index=database_indexes[target_database],
         source_label="DatabaseMatch",
         target_label="DatabaseMatch",
         source_database=source_database,
         target_database=target_database,
         comparison=(
            f"{source_database}_vs_{target_database}"
         ),
         flags=f"-bprm cpus={threads}",
      )

   # Append all WU-BLAST cross comparisons
   mformat_specs = [
      (
         "consensus_vs_consensus.blastn.tsv",
         "consensus",
         "consensus",
         "Consensus",
         "Consensus",
         "BLASTN",
      ),
      (
         "retrovirus_vs_uniprot.blastx.tsv",
         "retrovirus",
         "uniprot",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTX",
      ),
      (
         "repbase_vs_uniprot.blastx.tsv",
         "repbase",
         "uniprot",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTX",
      ),
      (
         "our_known_reps_vs_uniprot.blastx.tsv",
         "our_known_reps",
         "uniprot",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTX",
      ),
      (
         "retrovirus_vs_gb_te.blastx.tsv",
         "retrovirus",
         "gb_te",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTX",
      ),
      (
         "repbase_vs_gb_te.blastx.tsv",
         "repbase",
         "gb_te",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTX",
      ),
      (
         "our_known_reps_vs_gb_te.blastx.tsv",
         "our_known_reps",
         "gb_te",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTX",
      ),
      (
         "uniprot_vs_gb_te.blastp.tsv",
         "uniprot",
         "gb_te",
         "DatabaseMatch",
         "DatabaseMatch",
         "BLASTP",
      ),
   ]

   all_indexes = {
      "consensus": consensus_index,
      **database_indexes,
   }
   all_lengths = {
      "consensus": consensus_lengths,
      **lengths,
   }

   for (
      filename,
      source_database,
      target_database,
      source_label,
      target_label,
      edge_type,
   ) in mformat_specs:
      target_count = len(all_indexes[target_database])
      flags = (
         f"-E 0.00001 -B {target_count} "
         f"-V {target_count} -gspmax=1 "
         f"-cpus={threads} mformat=3"
      )

      add_mformat_edges(
         relationships=relationships,
         report_path=cross_dir / filename,
         source_index=all_indexes[source_database],
         target_index=all_indexes[target_database],
         source_lengths=all_lengths[source_database],
         target_lengths=all_lengths[target_database],
         source_database=source_database,
         target_database=target_database,
         source_label=source_label,
         target_label=target_label,
         edge_type=edge_type,
         comparison=(
            f"{source_database}_vs_{target_database}"
         ),
         flags=flags,
      )

   output_tables = [
      (
         "consensus_nodes.tsv",
         CONSENSUS_COLUMNS,
         consensus_rows,
      ),
      (
         "repeat_nodes.tsv",
         REPEAT_COLUMNS,
         repeat_rows,
      ),
      (
         "repbase_nodes.tsv",
         REPBASE_COLUMNS,
         database_rows["repbase"],
      ),
      (
         "our_known_reps_nodes.tsv",
         OUR_KNOWN_COLUMNS,
         database_rows["our_known_reps"],
      ),
      (
         "uniprot_nodes.tsv",
         UNIPROT_COLUMNS,
         database_rows["uniprot"],
      ),
      (
         "gb_te_nodes.tsv",
         GB_TE_COLUMNS,
         database_rows["gb_te"],
      ),
      (
         "retrovirus_nodes.tsv",
         RETROVIRUS_COLUMNS,
         database_rows["retrovirus"],
      ),
      (
         "relationships.tsv",
         RELATIONSHIP_COLUMNS,
         relationships,
      ),
   ]

   for filename, columns, rows in output_tables:
      output_path = output_dir / filename
      write_tsv(output_path, columns, rows)
      print(f"{filename}\t{len(rows)}")


if __name__ == "__main__":
   main()