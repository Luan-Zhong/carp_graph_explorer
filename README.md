# carp_graph_explorer
This project aims to use neo4j to explore genome repeat identification and annotation results from CARP. It helps users better understand and interpret complex relationships between consensus sequences.

## Environment set up
neo4j docker container is used.
### Install docker and download neo4j image
```bash
sudo apt update
apt-cache policy docker-ce
sudo apt install -y   docker-ce   docker-ce-cli   containerd.io   docker-buildx-plugin   docker-compose-plugin
sudo systemctl enable --now docker
sudo docker pull neo4j:latest
sudo docker run -d --name neo4j -p 7474:7474 -p 7687:7687 -v neo4j_data:/data neo4j:latest
```
Visit `localhost:7474` in your browser, and you will see neo4j interface

