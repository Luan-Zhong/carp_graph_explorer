# CARP graph explorer
This project aims to use neo4j to explore genome repeat identification and annotation results from CARP. It helps users better understand and interpret complex relationships between consensus sequences.

## Environment set up
neo4j docker container is used.
### Install docker and download neo4j image
```bash
sudo apt update
apt-cache policy docker-ce
sudo apt install -y   docker-ce   docker-ce-cli   containerd.io   docker-buildx-plugin   docker-compose-plugin
sudo systemctl enable --now docker
# Download image
sudo docker pull neo4j:latest
# Run neo4j
sudo docker run -d --name neo4j -p 7474:7474 -p 7687:7687 -v neo4j_data:/data neo4j:latest
```
Visit `localhost:7474` in your browser, and you will see neo4j interface. By default neo4j username and password are both `neo4j`

If you running neo4j with `ssh` and view in lcoal machine, run this command in local machine terminal
```bash
ssh -L 7474:localhost:7474 -L 7687:localhost:7687 <user.name>@<ip.address>
```
Then visit `localhost:7474` will bring you to remote neo4j interface. 
Mount data if you use `ssh`
```bash
# Stop docker
sudo docker stop neo4j
PROJECT_DIR=<your/path>snkm_carp_censor_abblast_repeatmasker
NEO4J_IMPORT_DIR=${PROJECT_DIR}/output/test_input/14_neo4j

sudo docker run --detach \
--name neo4j \
--publish 127.0.0.1:7474:7474 \
--publish 127.0.0.1:7687:7687 \
--env NEO4J_server_directories_import=/import \
--env NEO4J_dbms_security_allow__csv__import__from__file__urls=true \
--volume neo4j_data:/data \
--volume "${NEO4J_IMPORT_DIR}:/import:ro" \
neo4j:latest

sudo docker exec neo4j \
ls -l /import/nodes.tsv /import/edges.tsv
```


### Make node and relation list
```bash
# Generate reference length table
python3 neo4j_src/export_reference_lengths.py --config config_censor_wublast_repeatmasker.yaml
python3 neo4j_src/build_neo4j_tables.py --sample-dir output/test_input --config config_censor_wublast_repeatmasker.yaml --output-dir output/test_input/14_neo4j
```
### Load it to neo4j
```bash
read -rsp "Neo4j password: " NEO4J_PASSWORD
echo

sudo docker exec -i neo4j \
   cypher-shell \
   --username neo4j \
   --password "${NEO4J_PASSWORD}" \
   < neo4j_src/import_neo4j_tables.cypher

unset NEO4J_PASSWORD
```

```bash
PROJECT_DIR=<your/path>/snkm_carp_censor_abblast_repeatmasker
NEO4J_IMPORT_DIR=${PROJECT_DIR}/output/test_input/14_neo4j
NEO4J_PASSWORD='<your/neo4j/password>'

docker volume create carp_neo4j_data

docker run --detach --name carp-neo4j --publish 7474:7474 --publish 7687:7687 --env "NEO4J_AUTH=neo4j/${NEO4J_PASSWORD}" --volume carp_neo4j_data:/data --volume "${NEO4J_IMPORT_DIR}:/import:ro" neo4j:2026.09.0
```
In neo4j interface 
```Cypher
CREATE CONSTRAINT sequence_node_key IF NOT EXISTS
FOR (n:SequenceNode)
REQUIRE n.node_key IS UNIQUE;
```

Load nodes
```Cypher
// Read the TSV header and expose every column through row
LOAD CSV WITH HEADERS
FROM 'file:///nodes.tsv' AS row
FIELDTERMINATOR '\u0009'

// node_key is the stable identifier used by edges
MERGE (n:SequenceNode {node_key: row.node_key})

// Add Consensus, Repeat, or DatabaseMatch as an additional label
SET n:$(row.node_type)

// Store the common string properties
SET n.id = row.id,
    n.node_type = row.node_type,
    n.Seq = CASE WHEN row.Seq = '' THEN null ELSE row.Seq END,
    n.Species = CASE WHEN row.Species = '' THEN null ELSE row.Species END,
    n.Assembly = CASE WHEN row.Assembly = '' THEN null ELSE row.Assembly END,
    n.db = CASE WHEN row.db = '' THEN null ELSE row.db END,
    n.Gen_strand = CASE WHEN row.Gen_strand = '' THEN null ELSE row.Gen_strand END,
    n.name = CASE WHEN row.name = '' THEN null ELSE row.name END,
    n.desc = CASE WHEN row.desc = '' THEN null ELSE row.desc END,
    n.RepType = CASE WHEN row.RepType = '' THEN null ELSE row.RepType END,
    n.RepSubType = CASE WHEN row.RepSubType = '' THEN null ELSE row.RepSubType END

// Convert numeric TSV text into Neo4j numeric values
SET n.krishna_minLength =
        CASE
            WHEN row.krishna_minLength = '' THEN null
            ELSE toInteger(row.krishna_minLength)
        END,
    n.krishna_pct_id =
        CASE
            WHEN row.krishna_pct_id = '' THEN null
            ELSE toFloat(row.krishna_pct_id)
        END,
    n.fam_members =
        CASE
            WHEN row.fam_members = '' THEN null
            ELSE toInteger(row.fam_members)
        END,
    n.Gen_start =
        CASE
            WHEN row.Gen_start = '' THEN null
            ELSE toInteger(row.Gen_start)
        END,
    n.Gen_end =
        CASE
            WHEN row.Gen_end = '' THEN null
            ELSE toInteger(row.Gen_end)
        END;
```
View nodes
```Cypher
MATCH (n:SequenceNode)
RETURN n.node_type AS node_type,
       count(n) AS node_count
ORDER BY node_type;
```
Load relationship

```bash
// Read the relationship TSV file
LOAD CSV WITH HEADERS
FROM 'file:///edges.tsv' AS row
FIELDTERMINATOR '\u0009'

// Locate both endpoints using the unique node_key
MATCH (source:SequenceNode {node_key: row.source_node_key})
MATCH (target:SequenceNode {node_key: row.target_node_key})

// Use IGOR, CENSOR, BLASTX, or TBLASTX as the relationship type
MERGE (source)-[r:$(row.edge_type) {edge_id: row.edge_id}]->(target)

// Store string-valued alignment properties
SET r.Aligner = CASE WHEN row.Aligner = '' THEN null ELSE row.Aligner END,
    r.flags = CASE WHEN row.flags = '' THEN null ELSE row.flags END,
    r.Qstrand = CASE WHEN row.Qstrand = '' THEN null ELSE row.Qstrand END,
    r.Sstrand = CASE WHEN row.Sstrand = '' THEN null ELSE row.Sstrand END,
    r.orientation = CASE WHEN row.orientation = '' THEN null ELSE row.orientation END,
    r.source_file = CASE WHEN row.source_file = '' THEN null ELSE row.source_file END

// Store coordinate columns as integers
SET r.Qstart =
        CASE WHEN row.Qstart = '' THEN null ELSE toInteger(row.Qstart) END,
    r.Qstop =
        CASE WHEN row.Qstop = '' THEN null ELSE toInteger(row.Qstop) END,
    r.Sstart =
        CASE WHEN row.Sstart = '' THEN null ELSE toInteger(row.Sstart) END,
    r.Sstop =
        CASE WHEN row.Sstop = '' THEN null ELSE toInteger(row.Sstop) END,
    r.source_line =
        CASE WHEN row.source_line = '' THEN null ELSE toInteger(row.source_line) END

// Store scores, E-values, and identity as floating-point numbers
SET r.Score =
        CASE WHEN row.Score = '' THEN null ELSE toFloat(row.Score) END,
    r.Bitscore =
        CASE WHEN row.Bitscore = '' THEN null ELSE toFloat(row.Bitscore) END,
    r.Evalue =
        CASE WHEN row.Evalue = '' THEN null ELSE toFloat(row.Evalue) END,
    r.Q_pct_id =
        CASE WHEN row.Q_pct_id = '' THEN null ELSE toFloat(row.Q_pct_id) END;
```
View relationship
```
MATCH ()-[r]->()
RETURN count(r) AS total_relationships;
```

View graph
```
// Limit 25
MATCH path =
    (repeat:Repeat)-[:IGOR]->
    (consensus:Consensus)-[hit:CENSOR|BLASTX|TBLASTX]->
    (reference:DatabaseMatch)
RETURN path
LIMIT 25;
// Whole graph
MATCH path =
    (repeat:Repeat)-[:IGOR]->
    (consensus:Consensus)-[hit:CENSOR|BLASTX|TBLASTX]->
    (reference:DatabaseMatch)
RETURN path
```
