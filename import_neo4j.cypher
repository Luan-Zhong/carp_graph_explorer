// This script loads nodes and relationships into Neo4j
// Run from the neo4j_src directory with authentication disabled
// sudo docker exec -i neo4j cypher-shell --format plain < import_neo4j.cypher
// Delete the existing graph before rebuilding it
MATCH (node)
DETACH DELETE node;


// Remove constraints created by earlier import scripts
DROP CONSTRAINT sequence_node_key IF EXISTS;
DROP CONSTRAINT consensus_node_key IF EXISTS;
DROP CONSTRAINT repeat_node_key IF EXISTS;
DROP CONSTRAINT database_match_node_key IF EXISTS;


// Create one uniqueness constraint for each actual node category
CREATE CONSTRAINT consensus_node_key IF NOT EXISTS
FOR (node:Consensus)
REQUIRE node.node_key IS UNIQUE;

CREATE CONSTRAINT repeat_node_key IF NOT EXISTS
FOR (node:Repeat)
REQUIRE node.node_key IS UNIQUE;

CREATE CONSTRAINT database_match_node_key IF NOT EXISTS
FOR (node:DatabaseMatch)
REQUIRE node.node_key IS UNIQUE;


// Import Consensus nodes
LOAD CSV WITH HEADERS
FROM 'file:///consensus_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:Consensus {node_key: row.node_key})

SET node += {
    id: row.id,
    node_type: row.node_type,
    seq: row.seq,
    krishna_min_length:
        CASE
            WHEN row.krishna_min_length = '' THEN null
            ELSE toInteger(row.krishna_min_length)
        END,
    krishna_pct_id:
        CASE
            WHEN row.krishna_pct_id = '' THEN null
            ELSE toFloat(row.krishna_pct_id)
        END,
    fam_members:
        CASE
            WHEN row.fam_members = '' THEN null
            ELSE toInteger(row.fam_members)
        END,
    classification:
        CASE
            WHEN row.classification = '' THEN null
            ELSE row.classification
        END,
    name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END,
    desc:
        CASE
            WHEN row.desc = '' THEN null
            ELSE row.desc
        END
};


// Import genomic Repeat nodes
LOAD CSV WITH HEADERS
FROM 'file:///repeat_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:Repeat {node_key: row.node_key})

SET node += {
    id: row.id,
    node_type: row.node_type,
    assembly:
        CASE
            WHEN row.assembly = '' THEN null
            ELSE row.assembly
        END,
    gen_strand:
        CASE
            WHEN row.gen_strand = '' THEN null
            ELSE row.gen_strand
        END,
    gen_start:
        CASE
            WHEN row.gen_start = '' THEN null
            ELSE toInteger(row.gen_start)
        END,
    gen_end:
        CASE
            WHEN row.gen_end = '' THEN null
            ELSE toInteger(row.gen_end)
        END,
    name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END
};


// Import RepBase nodes
LOAD CSV WITH HEADERS
FROM 'file:///repbase_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:DatabaseMatch {node_key: row.node_key})

SET node += {
    node_type: row.node_type,
    db: row.db,
    repbase_subfamily:
        CASE
            WHEN row.repbase_subfamily = '' THEN null
            ELSE row.repbase_subfamily
        END,
    species:
        CASE
            WHEN row.species = '' THEN null
            ELSE row.species
        END,
    repeat_label:
        CASE
            WHEN row.repeat_label = '' THEN null
            ELSE row.repeat_label
        END,
    root:
        CASE
            WHEN row.root = '' THEN null
            ELSE row.root
        END,
    type:
        CASE
            WHEN row.type = '' THEN null
            ELSE row.type
        END,
    superfamily:
        CASE
            WHEN row.superfamily = '' THEN null
            ELSE row.superfamily
        END,
    family:
        CASE
            WHEN row.family = '' THEN null
            ELSE row.family
        END,
    length:
        CASE
            WHEN row.length = '' THEN null
            ELSE toInteger(row.length)
        END,
    display_name:
        CASE
            WHEN row.repbase_subfamily = '' THEN null
            ELSE row.repbase_subfamily
        END
};


// Import our_known_reps nodes
LOAD CSV WITH HEADERS
FROM 'file:///our_known_reps_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:DatabaseMatch {node_key: row.node_key})

SET node += {
    node_type: row.node_type,
    db: row.db,
    name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END,
    desc:
        CASE
            WHEN row.desc = '' THEN null
            ELSE row.desc
        END,
    length:
        CASE
            WHEN row.length = '' THEN null
            ELSE toInteger(row.length)
        END,
    display_name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END
};


// Import UniProt nodes
LOAD CSV WITH HEADERS
FROM 'file:///uniprot_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:DatabaseMatch {node_key: row.node_key})

SET node += {
    node_type: row.node_type,
    db: row.db,
    uniprot_accession:
        CASE
            WHEN row.uniprot_accession = '' THEN null
            ELSE row.uniprot_accession
        END,
    uniprot_entry_name:
        CASE
            WHEN row.uniprot_entry_name = '' THEN null
            ELSE row.uniprot_entry_name
        END,
    protein_name:
        CASE
            WHEN row.protein_name = '' THEN null
            ELSE row.protein_name
        END,
    species:
        CASE
            WHEN row.species = '' THEN null
            ELSE row.species
        END,
    ncbi_taxonomy_id:
        CASE
            WHEN row.ncbi_taxonomy_id = '' THEN null
            ELSE toInteger(row.ncbi_taxonomy_id)
        END,
    gene_name:
        CASE
            WHEN row.gene_name = '' THEN null
            ELSE row.gene_name
        END,
    protein_existence:
        CASE
            WHEN row.protein_existence = '' THEN null
            ELSE toInteger(row.protein_existence)
        END,
    sequence_version:
        CASE
            WHEN row.sequence_version = '' THEN null
            ELSE toInteger(row.sequence_version)
        END,
    length:
        CASE
            WHEN row.length = '' THEN null
            ELSE toInteger(row.length)
        END,
    display_name:
        CASE
            WHEN row.uniprot_entry_name = '' THEN null
            ELSE row.uniprot_entry_name
        END
};


// Import GB_TE nodes
LOAD CSV WITH HEADERS
FROM 'file:///gb_te_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:DatabaseMatch {node_key: row.node_key})

SET node += {
    node_type: row.node_type,
    db: row.db,
    genbank_protein_accession:
        CASE
            WHEN row.genbank_protein_accession = '' THEN null
            ELSE row.genbank_protein_accession
        END,
    name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END,
    desc:
        CASE
            WHEN row.desc = '' THEN null
            ELSE row.desc
        END,
    species:
        CASE
            WHEN row.species = '' THEN null
            ELSE row.species
        END,
    length:
        CASE
            WHEN row.length = '' THEN null
            ELSE toInteger(row.length)
        END,
    display_name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END
};


// Import retrovirus nodes
LOAD CSV WITH HEADERS
FROM 'file:///retrovirus_nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

MERGE (node:DatabaseMatch {node_key: row.node_key})

SET node += {
    node_type: row.node_type,
    db: row.db,
    ncbi_accession:
        CASE
            WHEN row.ncbi_accession = '' THEN null
            ELSE row.ncbi_accession
        END,
    name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END,
    desc:
        CASE
            WHEN row.desc = '' THEN null
            ELSE row.desc
        END,
    length:
        CASE
            WHEN row.length = '' THEN null
            ELSE toInteger(row.length)
        END,
    display_name:
        CASE
            WHEN row.name = '' THEN null
            ELSE row.name
        END
};


// Import all relationships using the edge_type column
LOAD CSV WITH HEADERS
FROM 'file:///relationships.tsv' AS row
FIELDTERMINATOR '\u0009'

CALL {
    WITH row

    MATCH (
        source:$(row.source_label) {
            node_key: row.source_node_key
        }
    )
    MATCH (
        target:$(row.target_label) {
            node_key: row.target_node_key
        }
    )

    MERGE (
        source
    )-[
        relationship:$(row.edge_type) {
            edge_id: row.edge_id
        }
    ]->(
        target
    )

    SET relationship += {
        edge_type: row.edge_type,
        aligner:
            CASE
                WHEN row.aligner = '' THEN null
                ELSE row.aligner
            END,
        flags:
            CASE
                WHEN row.flags = '' THEN null
                ELSE row.flags
            END,
        q_start:
            CASE
                WHEN row.q_start = '' THEN null
                ELSE toInteger(row.q_start)
            END,
        q_stop:
            CASE
                WHEN row.q_stop = '' THEN null
                ELSE toInteger(row.q_stop)
            END,
        s_start:
            CASE
                WHEN row.s_start = '' THEN null
                ELSE toInteger(row.s_start)
            END,
        s_stop:
            CASE
                WHEN row.s_stop = '' THEN null
                ELSE toInteger(row.s_stop)
            END,
        alignment_length:
            CASE
                WHEN row.alignment_length = '' THEN null
                ELSE toInteger(row.alignment_length)
            END,
        score:
            CASE
                WHEN row.score = '' THEN null
                ELSE toFloat(row.score)
            END,
        bitscore:
            CASE
                WHEN row.bitscore = '' THEN null
                ELSE toFloat(row.bitscore)
            END,
        evalue:
            CASE
                WHEN row.evalue = '' THEN null
                ELSE toFloat(row.evalue)
            END,
        q_strand:
            CASE
                WHEN row.q_strand = '' THEN null
                ELSE row.q_strand
            END,
        s_strand:
            CASE
                WHEN row.s_strand = '' THEN null
                ELSE row.s_strand
            END,
        identity_pct:
            CASE
                WHEN row.identity_pct = '' THEN null
                ELSE toFloat(row.identity_pct)
            END,
        orientation:
            CASE
                WHEN row.orientation = '' THEN null
                ELSE row.orientation
            END,
        similarity_pct:
            CASE
                WHEN row.similarity_pct = '' THEN null
                ELSE toFloat(row.similarity_pct)
            END,
        mm_ts:
            CASE
                WHEN row.mm_ts = '' THEN null
                ELSE toFloat(row.mm_ts)
            END,
        query_coverage:
            CASE
                WHEN row.query_coverage = '' THEN null
                ELSE toFloat(row.query_coverage)
            END,
        reference_coverage:
            CASE
                WHEN row.reference_coverage = '' THEN null
                ELSE toFloat(row.reference_coverage)
            END,
        alignment_strength:
            CASE
                WHEN row.alignment_strength = '' THEN null
                ELSE toFloat(row.alignment_strength)
            END,
        assembly:
            CASE
                WHEN row.assembly = '' THEN null
                ELSE row.assembly
            END,
        genomic_gap:
            CASE
                WHEN row.genomic_gap = '' THEN null
                ELSE toInteger(row.genomic_gap)
            END,
        source_file:
            CASE
                WHEN row.source_file = '' THEN null
                ELSE row.source_file
            END,
        source_line:
            CASE
                WHEN row.source_line = '' THEN null
                ELSE toInteger(row.source_line)
            END,
        comparison:
            CASE
                WHEN row.comparison = '' THEN null
                ELSE row.comparison
            END
    }
} IN TRANSACTIONS OF 10000 ROWS;


// Report imported node counts
MATCH (node)
RETURN
    labels(node) AS node_labels,
    node.node_type AS node_type,
    node.db AS database,
    count(node) AS node_count
ORDER BY
    node_type,
    database;


// Report imported relationship counts
MATCH ()-[relationship]->()
RETURN
    type(relationship) AS relationship_type,
    count(relationship) AS relationship_count
ORDER BY
    relationship_type;