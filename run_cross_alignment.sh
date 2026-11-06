#!/usr/bin/env bash

set -euo pipefail

# This script runs every cross-database alignment required by Neo4j
# Run this script from the neo4j_src directory
# Usage:
# bash run_cross_alignment.sh \
#    ../output/test_input \
#    ../config_censor_wublast_repeatmasker.yaml
if [[ ${#} -ne 2 ]]; then
   echo "[ERROR] Usage: bash run_cross_alignment.sh SAMPLE_DIR CONFIG_FILE"
   exit 1
fi

# Resolve command-line paths before changing working directories
SAMPLE_DIR=$(realpath "${1}")
CONFIG_FILE=$(realpath "${2}")
PROJECT_DIR=$(dirname "${CONFIG_FILE}")

# Define program and output directories
SIF_FILE=${PROJECT_DIR}/src/CARP_05_w_repeatmasker_R.sif
NEO4J_DIR=${SAMPLE_DIR}/14_neo4j
LENGTH_DIR=${NEO4J_DIR}/reference_lengths
ALIGNMENT_DIR=${NEO4J_DIR}/cross_alignment
XDF_DIR=${ALIGNMENT_DIR}/xdf
LOG_DIR=${ALIGNMENT_DIR}/logs
LOG_FILE=${LOG_DIR}/run_cross_alignment.log

# Define selected-reference length tables
REPBASE_LENGTH_FILE=${LENGTH_DIR}/repbase_lengths.tsv
OUR_KNOWN_LENGTH_FILE=${LENGTH_DIR}/our_known_reps_lengths.tsv
UNIPROT_LENGTH_FILE=${LENGTH_DIR}/uniprot_lengths.tsv
GB_TE_LENGTH_FILE=${LENGTH_DIR}/gb_te_lengths.tsv
RETROVIRUS_LENGTH_FILE=${LENGTH_DIR}/retrovirus_lengths.tsv

# Define temporary identifier lists
REPBASE_ID_FILE=${ALIGNMENT_DIR}/repbase_ids.txt
OUR_KNOWN_ID_FILE=${ALIGNMENT_DIR}/our_known_reps_ids.txt
UNIPROT_ID_FILE=${ALIGNMENT_DIR}/uniprot_ids.txt
GB_TE_ID_FILE=${ALIGNMENT_DIR}/gb_te_ids.txt
RETROVIRUS_ID_FILE=${ALIGNMENT_DIR}/retrovirus_ids.txt

# Define selected FASTA files
CONSENSUS_FASTA=${ALIGNMENT_DIR}/matched_consensus.fa
REPBASE_FASTA=${ALIGNMENT_DIR}/matched_repbase.fa
OUR_KNOWN_FASTA=${ALIGNMENT_DIR}/matched_our_known_reps.fa
UNIPROT_FASTA=${ALIGNMENT_DIR}/matched_uniprot.fa
GB_TE_FASTA=${ALIGNMENT_DIR}/matched_gb_te.fa
RETROVIRUS_FASTA=${ALIGNMENT_DIR}/matched_retrovirus.fa

# Define XDF database prefixes
CONSENSUS_DB_PREFIX=${XDF_DIR}/matched_consensus
UNIPROT_DB_PREFIX=${XDF_DIR}/matched_uniprot
GB_TE_DB_PREFIX=${XDF_DIR}/matched_gb_te

# Define final cross-alignment result files
CONSENSUS_BLASTN_FILE=${ALIGNMENT_DIR}/consensus_vs_consensus.blastn.tsv
CONSENSUS_BLASTN_RAW_FILE=${ALIGNMENT_DIR}/consensus_vs_consensus.raw.blastn.tsv

RETROVIRUS_REPBASE_MAP=${ALIGNMENT_DIR}/retrovirus_vs_repbase.censor.map
OUR_KNOWN_REPBASE_MAP=${ALIGNMENT_DIR}/our_known_reps_vs_repbase.censor.map
RETROVIRUS_OUR_KNOWN_MAP=${ALIGNMENT_DIR}/retrovirus_vs_our_known_reps.censor.map

RETROVIRUS_UNIPROT_FILE=${ALIGNMENT_DIR}/retrovirus_vs_uniprot.blastx.tsv
REPBASE_UNIPROT_FILE=${ALIGNMENT_DIR}/repbase_vs_uniprot.blastx.tsv
OUR_KNOWN_UNIPROT_FILE=${ALIGNMENT_DIR}/our_known_reps_vs_uniprot.blastx.tsv

RETROVIRUS_GB_TE_FILE=${ALIGNMENT_DIR}/retrovirus_vs_gb_te.blastx.tsv
REPBASE_GB_TE_FILE=${ALIGNMENT_DIR}/repbase_vs_gb_te.blastx.tsv
OUR_KNOWN_GB_TE_FILE=${ALIGNMENT_DIR}/our_known_reps_vs_gb_te.blastx.tsv

UNIPROT_GB_TE_FILE=${ALIGNMENT_DIR}/uniprot_vs_gb_te.blastp.tsv

mkdir -p "${ALIGNMENT_DIR}"
mkdir -p "${XDF_DIR}"
mkdir -p "${LOG_DIR}"

# Record terminal output in both the terminal and log file
exec > >(tee "${LOG_FILE}") 2>&1

echo Start time is `date`
echo Running on `hostname`

# Record the end time even if one command fails
trap 'echo End time is `date`' EXIT

# Read one top-level scalar value from the YAML config
yaml_value()
{
   local KEY=${1}

   awk -F ':' -v KEY="${KEY}" '
      $1 ~ "^[[:space:]]*" KEY "[[:space:]]*$" {
         VALUE = $0
         sub(/^[^:]*:[[:space:]]*/, "", VALUE)
         gsub(/^[[:space:]]+|[[:space:]]+$/, "", VALUE)
         gsub(/^"|"$/, "", VALUE)
         print VALUE
         exit
      }
   ' "${CONFIG_FILE}"
}

MAX_THREADS=$(yaml_value max_threads)
REPBASE_LIBRARY_VALUE=$(yaml_value repbase_library)
OUR_KNOWN_LIBRARY_VALUE=$(yaml_value our_known_library)
SWISSPROT_LIBRARY_VALUE=$(yaml_value swissprot_library)
GB_TE_LIBRARY_VALUE=$(yaml_value gb_te_library)
RETROVIRUS_LIBRARY_VALUE=$(yaml_value retrovirus_library)

# RepBase and our_known_reps are complete paths in the YAML config
REPBASE_LIBRARY=${PROJECT_DIR}/${REPBASE_LIBRARY_VALUE}
OUR_KNOWN_LIBRARY=${PROJECT_DIR}/${OUR_KNOWN_LIBRARY_VALUE}

# These three YAML values are database stems
UNIPROT_LIBRARY=${PROJECT_DIR}/lib/${SWISSPROT_LIBRARY_VALUE}.fasta
GB_TE_LIBRARY=${PROJECT_DIR}/lib/${GB_TE_LIBRARY_VALUE}.fa
RETROVIRUS_LIBRARY=${PROJECT_DIR}/lib/${RETROVIRUS_LIBRARY_VALUE}.fasta

CONSENSUS_SOURCE=${SAMPLE_DIR}/04_finalize_consensus/$(basename "${SAMPLE_DIR}")_ConsensusSequences.fa

APPTAINER_COMMAND=(
   apptainer
   exec
   --bind "${PROJECT_DIR}:${PROJECT_DIR}"
   "${SIF_FILE}"
)

# Extract selected FASTA records and replace each header with its node identifier
# MODE selects the header convention used by one database
extract_selected_fasta()
{
   local MODE=${1}
   local ID_FILE=${2}
   local INPUT_FASTA=${3}
   local OUTPUT_FASTA=${4}

   awk \
      -v MODE="${MODE}" \
      -v ID_FILE="${ID_FILE}" \
      '
      BEGIN {
         while ((getline ID < ID_FILE) > 0) {
            sub(/\r$/, "", ID)

            if (ID != "") {
               WANTED[ID] = 1
            }
         }

         close(ID_FILE)
      }

      /^>/ {
         HEADER = substr($0, 2)
         split(HEADER, FIELD, /[[:space:]]+/)
         FIRST_FIELD = FIELD[1]
         ACCESSION = FIRST_FIELD

         if (MODE == "uniprot") {
            split(FIRST_FIELD, PIPE_FIELD, /\|/)
            ACCESSION = PIPE_FIELD[2]
         }
         else {
            sub(/^gb\|/, "", ACCESSION)
            sub(/\|$/, "", ACCESSION)
         }

         KEEP = ACCESSION in WANTED

         if (KEEP) {
            print ">" ACCESSION
         }

         next
      }

      KEEP {
         print
      }
      ' "${INPUT_FASTA}" > "${OUTPUT_FASTA}"
}

# Convert the first length-table column into one identifier list
length_table_to_ids()
{
   local LENGTH_FILE=${1}
   local ID_FILE=${2}

   awk -F '\t' '
      NR > 1 && $1 != "" {
         sub(/\r$/, "", $1)
         print $1
      }
   ' "${LENGTH_FILE}" > "${ID_FILE}"
}

# Count FASTA records without loading sequences into memory
count_fasta_records()
{
   local FASTA_FILE=${1}

   awk '
      /^>/ {
         COUNT++
      }

      END {
         print COUNT + 0
      }
   ' "${FASTA_FILE}"
}

# Validate host-side inputs
for INPUT_FILE in \
   "${SIF_FILE}" \
   "${CONSENSUS_SOURCE}" \
   "${REPBASE_LIBRARY}" \
   "${OUR_KNOWN_LIBRARY}" \
   "${UNIPROT_LIBRARY}" \
   "${GB_TE_LIBRARY}" \
   "${RETROVIRUS_LIBRARY}" \
   "${REPBASE_LENGTH_FILE}" \
   "${OUR_KNOWN_LENGTH_FILE}" \
   "${UNIPROT_LENGTH_FILE}" \
   "${GB_TE_LENGTH_FILE}" \
   "${RETROVIRUS_LENGTH_FILE}"
do
   if [[ ! -f "${INPUT_FILE}" ]]; then
      echo "[ERROR] Required input file does not exist: ${INPUT_FILE}"
      exit 1
   fi
done

if ! command -v apptainer >/dev/null 2>&1; then
   echo "[ERROR] Required host command is not available: apptainer"
   exit 1
fi

# Confirm that the active CARP container provides every required program
for PROGRAM in xdformat blastn blastx blastp censor
do
   if ! "${APPTAINER_COMMAND[@]}" \
      sh -c "command -v ${PROGRAM}" \
      >/dev/null 2>&1
   then
      echo "[ERROR] Required command is unavailable inside ${SIF_FILE}: ${PROGRAM}"
      exit 1
   fi
done

echo "Preparing selected FASTA records"

# Copy the final Consensus FASTA while normalizing each header to its first field
awk '
   /^>/ {
      HEADER = substr($0, 2)
      split(HEADER, FIELD, /[[:space:]]+/)
      print ">" FIELD[1]
      next
   }

   {
      print
   }
' "${CONSENSUS_SOURCE}" > "${CONSENSUS_FASTA}"

length_table_to_ids "${REPBASE_LENGTH_FILE}" "${REPBASE_ID_FILE}"
length_table_to_ids "${OUR_KNOWN_LENGTH_FILE}" "${OUR_KNOWN_ID_FILE}"
length_table_to_ids "${UNIPROT_LENGTH_FILE}" "${UNIPROT_ID_FILE}"
length_table_to_ids "${GB_TE_LENGTH_FILE}" "${GB_TE_ID_FILE}"
length_table_to_ids "${RETROVIRUS_LENGTH_FILE}" "${RETROVIRUS_ID_FILE}"

extract_selected_fasta \
   repbase \
   "${REPBASE_ID_FILE}" \
   "${REPBASE_LIBRARY}" \
   "${REPBASE_FASTA}"

extract_selected_fasta \
   our_known_reps \
   "${OUR_KNOWN_ID_FILE}" \
   "${OUR_KNOWN_LIBRARY}" \
   "${OUR_KNOWN_FASTA}"

extract_selected_fasta \
   uniprot \
   "${UNIPROT_ID_FILE}" \
   "${UNIPROT_LIBRARY}" \
   "${UNIPROT_FASTA}"

extract_selected_fasta \
   gb_te \
   "${GB_TE_ID_FILE}" \
   "${GB_TE_LIBRARY}" \
   "${GB_TE_FASTA}"

extract_selected_fasta \
   retrovirus \
   "${RETROVIRUS_ID_FILE}" \
   "${RETROVIRUS_LIBRARY}" \
   "${RETROVIRUS_FASTA}"

CONSENSUS_COUNT=$(count_fasta_records "${CONSENSUS_FASTA}")
REPBASE_COUNT=$(count_fasta_records "${REPBASE_FASTA}")
OUR_KNOWN_COUNT=$(count_fasta_records "${OUR_KNOWN_FASTA}")
UNIPROT_COUNT=$(count_fasta_records "${UNIPROT_FASTA}")
GB_TE_COUNT=$(count_fasta_records "${GB_TE_FASTA}")
RETROVIRUS_COUNT=$(count_fasta_records "${RETROVIRUS_FASTA}")

echo "Consensus sequence count: ${CONSENSUS_COUNT}"
echo "RepBase sequence count: ${REPBASE_COUNT}"
echo "our_known_reps sequence count: ${OUR_KNOWN_COUNT}"
echo "UniProt sequence count: ${UNIPROT_COUNT}"
echo "GB_TE sequence count: ${GB_TE_COUNT}"
echo "retrovirus sequence count: ${RETROVIRUS_COUNT}"

if [[ ${CONSENSUS_COUNT} -eq 0 ]]; then
   echo "[ERROR] No Consensus sequences were found"
   exit 1
fi

# Remove only XDF files produced by this script
rm -f \
   "${CONSENSUS_DB_PREFIX}.xnd" \
   "${CONSENSUS_DB_PREFIX}.xni" \
   "${CONSENSUS_DB_PREFIX}.xns" \
   "${CONSENSUS_DB_PREFIX}.xnt" \
   "${UNIPROT_DB_PREFIX}.xpd" \
   "${UNIPROT_DB_PREFIX}.xpi" \
   "${UNIPROT_DB_PREFIX}.xps" \
   "${UNIPROT_DB_PREFIX}.xpt" \
   "${GB_TE_DB_PREFIX}.xpd" \
   "${GB_TE_DB_PREFIX}.xpi" \
   "${GB_TE_DB_PREFIX}.xps" \
   "${GB_TE_DB_PREFIX}.xpt"

echo "Building Consensus nucleotide XDF database"

"${APPTAINER_COMMAND[@]}" \
   xdformat \
   -n \
   -I \
   -o "${CONSENSUS_DB_PREFIX}" \
   "${CONSENSUS_FASTA}"

if [[ ${UNIPROT_COUNT} -gt 0 ]]; then
   echo "Building UniProt protein XDF database"

   "${APPTAINER_COMMAND[@]}" \
      xdformat \
      -p \
      -I \
      -o "${UNIPROT_DB_PREFIX}" \
      "${UNIPROT_FASTA}"
fi

if [[ ${GB_TE_COUNT} -gt 0 ]]; then
   echo "Building GB_TE protein XDF database"

   "${APPTAINER_COMMAND[@]}" \
      xdformat \
      -p \
      -I \
      -o "${GB_TE_DB_PREFIX}" \
      "${GB_TE_FASTA}"
fi

echo "Running Consensus versus Consensus BLASTN"

# WU-BLAST still performs one shared all-versus-all search
# The AWK step removes only self hits and preserves A-to-B and B-to-A
"${APPTAINER_COMMAND[@]}" \
   blastn \
   "${CONSENSUS_DB_PREFIX}" \
   "${CONSENSUS_FASTA}" \
   -E 0.00001 \
   -B "${CONSENSUS_COUNT}" \
   -V "${CONSENSUS_COUNT}" \
   -gspmax=1 \
   -cpus="${MAX_THREADS}" \
   mformat=3 \
   > "${CONSENSUS_BLASTN_RAW_FILE}"

awk '
   BEGIN {
      FS = OFS = "\t"
   }

   /^#/ {
      print
      next
   }

   NF > 1 && $1 != $2 {
      print
   }
' "${CONSENSUS_BLASTN_RAW_FILE}" > "${CONSENSUS_BLASTN_FILE}"

rm -f "${CONSENSUS_BLASTN_RAW_FILE}"

echo "Running retrovirus versus RepBase CENSOR"

if [[ ${RETROVIRUS_COUNT} -gt 0 && ${REPBASE_COUNT} -gt 0 ]]; then
   rm -f "${RETROVIRUS_FASTA}.map"

   (
      cd "${ALIGNMENT_DIR}"

      "${APPTAINER_COMMAND[@]}" \
         censor \
         -bprm cpus="${MAX_THREADS}" \
         -lib matched_repbase.fa \
         matched_retrovirus.fa
   )

   mv "${RETROVIRUS_FASTA}.map" "${RETROVIRUS_REPBASE_MAP}"
else
   : > "${RETROVIRUS_REPBASE_MAP}"
fi

echo "Running our_known_reps versus RepBase CENSOR"

if [[ ${OUR_KNOWN_COUNT} -gt 0 && ${REPBASE_COUNT} -gt 0 ]]; then
   rm -f "${OUR_KNOWN_FASTA}.map"

   (
      cd "${ALIGNMENT_DIR}"

      "${APPTAINER_COMMAND[@]}" \
         censor \
         -bprm cpus="${MAX_THREADS}" \
         -lib matched_repbase.fa \
         matched_our_known_reps.fa
   )

   mv "${OUR_KNOWN_FASTA}.map" "${OUR_KNOWN_REPBASE_MAP}"
else
   : > "${OUR_KNOWN_REPBASE_MAP}"
fi

echo "Running retrovirus versus our_known_reps CENSOR"

if [[ ${RETROVIRUS_COUNT} -gt 0 && ${OUR_KNOWN_COUNT} -gt 0 ]]; then
   rm -f "${RETROVIRUS_FASTA}.map"

   (
      cd "${ALIGNMENT_DIR}"

      "${APPTAINER_COMMAND[@]}" \
         censor \
         -bprm cpus="${MAX_THREADS}" \
         -lib matched_our_known_reps.fa \
         matched_retrovirus.fa
   )

   mv "${RETROVIRUS_FASTA}.map" "${RETROVIRUS_OUR_KNOWN_MAP}"
else
   : > "${RETROVIRUS_OUR_KNOWN_MAP}"
fi

echo "Running nucleotide versus protein BLASTX comparisons"

if [[ ${RETROVIRUS_COUNT} -gt 0 && ${UNIPROT_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastx \
      "${UNIPROT_DB_PREFIX}" \
      "${RETROVIRUS_FASTA}" \
      -E 0.00001 \
      -B "${UNIPROT_COUNT}" \
      -V "${UNIPROT_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${RETROVIRUS_UNIPROT_FILE}"
else
   : > "${RETROVIRUS_UNIPROT_FILE}"
fi

if [[ ${REPBASE_COUNT} -gt 0 && ${UNIPROT_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastx \
      "${UNIPROT_DB_PREFIX}" \
      "${REPBASE_FASTA}" \
      -E 0.00001 \
      -B "${UNIPROT_COUNT}" \
      -V "${UNIPROT_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${REPBASE_UNIPROT_FILE}"
else
   : > "${REPBASE_UNIPROT_FILE}"
fi

if [[ ${OUR_KNOWN_COUNT} -gt 0 && ${UNIPROT_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastx \
      "${UNIPROT_DB_PREFIX}" \
      "${OUR_KNOWN_FASTA}" \
      -E 0.00001 \
      -B "${UNIPROT_COUNT}" \
      -V "${UNIPROT_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${OUR_KNOWN_UNIPROT_FILE}"
else
   : > "${OUR_KNOWN_UNIPROT_FILE}"
fi

if [[ ${RETROVIRUS_COUNT} -gt 0 && ${GB_TE_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastx \
      "${GB_TE_DB_PREFIX}" \
      "${RETROVIRUS_FASTA}" \
      -E 0.00001 \
      -B "${GB_TE_COUNT}" \
      -V "${GB_TE_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${RETROVIRUS_GB_TE_FILE}"
else
   : > "${RETROVIRUS_GB_TE_FILE}"
fi

if [[ ${REPBASE_COUNT} -gt 0 && ${GB_TE_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastx \
      "${GB_TE_DB_PREFIX}" \
      "${REPBASE_FASTA}" \
      -E 0.00001 \
      -B "${GB_TE_COUNT}" \
      -V "${GB_TE_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${REPBASE_GB_TE_FILE}"
else
   : > "${REPBASE_GB_TE_FILE}"
fi

if [[ ${OUR_KNOWN_COUNT} -gt 0 && ${GB_TE_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastx \
      "${GB_TE_DB_PREFIX}" \
      "${OUR_KNOWN_FASTA}" \
      -E 0.00001 \
      -B "${GB_TE_COUNT}" \
      -V "${GB_TE_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${OUR_KNOWN_GB_TE_FILE}"
else
   : > "${OUR_KNOWN_GB_TE_FILE}"
fi

echo "Running UniProt versus GB_TE BLASTP"

if [[ ${UNIPROT_COUNT} -gt 0 && ${GB_TE_COUNT} -gt 0 ]]; then
   "${APPTAINER_COMMAND[@]}" \
      blastp \
      "${GB_TE_DB_PREFIX}" \
      "${UNIPROT_FASTA}" \
      -E 0.00001 \
      -B "${GB_TE_COUNT}" \
      -V "${GB_TE_COUNT}" \
      -gspmax=1 \
      -cpus="${MAX_THREADS}" \
      mformat=3 \
      > "${UNIPROT_GB_TE_FILE}"
else
   : > "${UNIPROT_GB_TE_FILE}"
fi

echo "Cross-alignment results: ${ALIGNMENT_DIR}"