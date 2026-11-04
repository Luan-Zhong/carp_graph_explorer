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
```
Visit `localhost:7474` in your browser, and you will see neo4j interface. By default neo4j username and password are both `neo4j`, but in here we will set no password for neo4j.

```bash
ssh -L 7474:localhost:7474 -L 7687:localhost:7687 <user.name>@<ip.address>
```
Then visit `localhost:7474` will bring you to remote neo4j interface. 
Mount data if you use `ssh`

```bash
PROJECT_DIR=<your/path>snkm_carp_censor_abblast_repeatmasker
NEO4J_IMPORT_DIR=${PROJECT_DIR}/output/test_input/14_neo4j
sudo docker run --detach \
--name neo4j \
--publish 127.0.0.1:7474:7474 \
--publish 127.0.0.1:7687:7687 \
--env NEO4J_server_directories_import=/import \
--env NEO4J_dbms_security_allow__csv__import__from__file__urls=true \
--env NEO4J_dbms_security_auth__enabled=false \
--volume neo4j_data:/data \
--volume "${NEO4J_IMPORT_DIR}:/import:ro" \
neo4j:latest
```


### Make node and relation list
```bash
# This script must be run from the neo4j_src directory
python3 export_reference_lengths.py --sample-dir ../output/test_input --config ../config_censor_wublast_repeatmasker.yaml
bash run_cross_alignment.sh ../output/test_input ../config_censor_wublast_repeatmasker.yaml
python3 build_neo4j_table.py --sample-dir ../output/test_input --config ../config_censor_wublast_repeatmasker.yaml --output-dir ../output/test_input/14_neo4j
# Neo4j authentication is disabled in the Docker container
sudo docker exec -i neo4j cypher-shell --format plain < import_neo4j.cypher
```

```bash
# Make sure you are in carp_graph_explorer
python3 -u -m http.server 28080 --bind 127.0.0.1 --directory visualization 2>&1 | tee ./visualization/neovis_http.log
```

If you are running neo4j in remote server and want to view graph in local machine browser, use this, run this in your local machine terminal
```bash
ssh -t \
   -o ExitOnForwardFailure=yes \
   -o ServerAliveInterval=30 \
   -o ServerAliveCountMax=3 \
   -L 127.0.0.1:28080:127.0.0.1:28080 \
   -L 127.0.0.1:27474:127.0.0.1:7474 \
   -L 127.0.0.1:27687:127.0.0.1:7687 \
   <username>@<ip_address> \
   'cd your/path/carp_graph_explorer && python3 -u -m http.server 28080 --bind 127.0.0.1 --directory visualization 2>&1 | tee ./visualization/neovis_http.log'
```

### Set up noevis.js browser
Make sure that 
27687 =  Local SSH forwarding port
7687  = Neo4j listening port on the remote host
<img width="1497" height="305" alt="Screenshot 2026-10-27 at 9 51 46 am" src="https://github.com/user-attachments/assets/2f829c8f-df15-4557-9166-59b92d138280" />

<br/>
After set up all these, visit http://localhost:28080/index.html in your browser for Neovis.js visualization.
Visit http://localhost:27474/browser/ to access neo4j browser.


### Explore your graph in browser
```cypher
// View whole graph
MATCH (source)-[relationship]->(target)
RETURN source, relationship, target;

// View all consensus and its repeats
MATCH path = (repeat:Repeat)-[:IGOR]->(consensus:Consensus)
RETURN path;

// View all chromosomes/ contigs
MATCH path = (node)-[relationship:IGOR|NEXT_REPEAT]->(target)
WHERE
    (node:Repeat AND target:Consensus)
    OR
    (node:Repeat AND target:Repeat)
RETURN path
LIMIT 500;

// View contig 1
MATCH path = (source)-[relationship:IGOR|NEXT_REPEAT]->(target)
WHERE
    (
        source:Repeat
        AND source.assembly = 'test_contig_1'
        AND target:Consensus
    )
    OR
    (
        source:Repeat
        AND source.assembly = 'test_contig_1'
        AND target:Repeat
        AND target.assembly = 'test_contig_1'
    )
RETURN path;


//contig1 + contig2 repeat only
MATCH path = (source:Repeat)-[:NEXT_REPEAT]->(target:Repeat)
WHERE source.assembly IN ['test_contig_1', 'test_contig_2']
  AND target.assembly IN ['test_contig_1', 'test_contig_2']
RETURN path;

// consensus + db node only
MATCH p = (a)-[r]->(b)
WHERE (a:Consensus OR a:DatabaseMatch)
  AND (b:Consensus OR b:DatabaseMatch)
RETURN p;
```
Count how many Consensus nodes point to each DatabaseMatch node, rank from high to low
```cypher
// Count how many Consensus nodes point to each DatabaseMatch node
MATCH (consensus:Consensus)-[]->(database:DatabaseMatch)

WITH
   database,
   count(DISTINCT consensus) AS consensus_count,
   collect(DISTINCT consensus.id) AS consensus_ids

RETURN
   database.node_key AS node_key,
   database.db AS database,

   // Select the database-specific display name
   CASE
      WHEN database.db = "RepBase"
         THEN database.repbase_subfamily
      WHEN database.db = "UniProt"
         THEN database.uniprot_entry_name
      WHEN database.db = "GB_TE"
         THEN database.genbank_protein_accession
      WHEN database.db = "retrovirus"
         THEN database.ncbi_accession
      WHEN database.db = "our_known_reps"
         THEN database.name
      ELSE database.node_key
   END AS node_name,

   consensus_count,
   consensus_ids

ORDER BY
   consensus_count DESC,
   database,
   node_name;
```

Count Repeat nodes that indirectly support each DatabaseMatch
```cypher
// Count Repeat nodes that indirectly support each DatabaseMatch
MATCH
   (repeat:Repeat)-[:IGOR]->
   (consensus:Consensus)-[]->
   (database:DatabaseMatch)

WITH
   database,
   count(DISTINCT repeat) AS repeat_count,
   count(DISTINCT consensus) AS consensus_count

RETURN
   database.node_key AS node_key,
   database.db AS database,

   // Select the database-specific display name
   CASE
      WHEN database.db = "RepBase"
         THEN database.repbase_subfamily
      WHEN database.db = "UniProt"
         THEN database.uniprot_entry_name
      WHEN database.db = "GB_TE"
         THEN database.genbank_protein_accession
      WHEN database.db = "retrovirus"
         THEN database.ncbi_accession
      WHEN database.db = "our_known_reps"
         THEN database.name
      ELSE database.node_key
   END AS node_name,

   consensus_count,
   repeat_count

ORDER BY
   repeat_count DESC,
   consensus_count DESC,
   database,
   node_name;
```
