// Minimum display distance for the strongest relationship
const MINIMUM_EDGE_LENGTH = 60;

// Maximum display distance for the weakest relationship
const MAXIMUM_EDGE_LENGTH = 320;

// Relationships without alignment_strength use this distance
const DEFAULT_EDGE_LENGTH = 190;

let neoViz = null;


/**
 * Convert a Neo4j numeric property into a JavaScript number
 *
 * Neo4j Float values are normally ordinary JavaScript numbers
 * Neo4j Integer values may instead provide a toNumber method
 */
function neo4jValueToNumber(value) {
   if (typeof value === "number") {
      return value;
   }

   if (
      value !== null
      && value !== undefined
      && typeof value.toNumber === "function"
   ) {
      return value.toNumber();
   }

   return Number(value);
}


/**
 * Convert alignment_strength into the visual edge length
 *
 * alignment_strength is expected to be between 0 and 1
 *
 * Examples:
 * 1.0 becomes 60 pixels
 * 0.5 becomes 190 pixels
 * 0.0 becomes 320 pixels
 */
function calculateEdgeLength(relationship) {
   const rawStrength =
      relationship.properties.alignment_strength;

   // IGOR and NEXT_REPEAT do not have alignment_strength
   if (
      rawStrength === null
      || rawStrength === undefined
   ) {
      return DEFAULT_EDGE_LENGTH;
   }

   const strength = neo4jValueToNumber(rawStrength);

   if (!Number.isFinite(strength)) {
      return DEFAULT_EDGE_LENGTH;
   }

   // Keep unexpected values inside the valid 0-to-1 interval
   const boundedStrength = Math.max(
      0,
      Math.min(1, strength),
   );

   const lengthRange =
      MAXIMUM_EDGE_LENGTH - MINIMUM_EDGE_LENGTH;

   // A larger strength produces a shorter edge
   return (
      MAXIMUM_EDGE_LENGTH
      - boundedStrength * lengthRange
   );
}


/**
 * Create a Neovis relationship configuration
 *
 * color controls the edge color
 *
 * useAlignmentStrength controls whether alignment_strength changes length
 *
 * fixedLength is used when useAlignmentStrength is false
 */
function createRelationshipConfig(
   color,
   useAlignmentStrength = true,
   fixedLength = DEFAULT_EDGE_LENGTH,
) {
   return {
      [NeoVis.NEOVIS_ADVANCED_CONFIG]: {
         static: {
            arrows: {
               to: {
                  enabled: true,
                  scaleFactor: 0.55,
               },
            },

            color: {
               color: color,
               highlight: color,
               hover: color,
               opacity: 0.75,
            },

            smooth: {
               enabled: true,
               type: "dynamic",
               roundness: 0.15,
            },
         },

         function: {
            // Use biological similarity to define the spring length
            length: useAlignmentStrength
               ? calculateEdgeLength
               : () => fixedLength,

            // Show BLASTN, CENSOR, IGOR and other relationship names
            label: (relationship) => relationship.type,

            // Show alignment measurements when the mouse hovers over an edge
            title: (relationship) => {
               const properties = relationship.properties;

               return [
                  `type: ${relationship.type}`,
                  `identity_pct: ${
                     properties.identity_pct ?? "NA"
                  }`,
                  `query_coverage: ${
                     properties.query_coverage ?? "NA"
                  }`,
                  `reference_coverage: ${
                     properties.reference_coverage ?? "NA"
                  }`,
                  `alignment_strength: ${
                     properties.alignment_strength ?? "NA"
                  }`,
                  `visual_length: ${
                     calculateEdgeLength(
                        relationship,
                     ).toFixed(2)
                  }`,
               ].join("<br>");
            },
         },
      },
   };
}


/**
 * Build the complete Neovis configuration
 *
 * serverUrl is normally bolt://127.0.0.1:27687 through the SSH tunnel
 *
 * query determines which graph subset is loaded
 */
function buildConfig(
   serverUrl,
   query,
) {
   return {
      containerId: "viz",

      neo4j: {
         serverUrl: serverUrl,

         // Neovis requires credential-shaped configuration
         // Neo4j ignores these values because authentication is disabled
         serverUser: "neo4j",
         serverPassword: "unused",
      },

      serverDatabase: "neo4j",

      labels: {
         Consensus: {
            label: "name",

            [NeoVis.NEOVIS_ADVANCED_CONFIG]: {
               static: {
                  shape: "dot",
                  size: 24,

                  color: {
                     background: "#c77dbb",
                     border: "#843b79",
                  },
               },

               function: {
                  title: (node) => {
                     return [
                        "node_type: Consensus",
                        `name: ${node.properties.name ?? ""}`,
                        `classification: ${
                           node.properties.classification ?? ""
                        }`,
                        `fam_members: ${
                           node.properties.fam_members ?? ""
                        }`,
                     ].join("<br>");
                  },
               },
            },
         },

         Repeat: {
            label: "name",

            [NeoVis.NEOVIS_ADVANCED_CONFIG]: {
               static: {
                  shape: "dot",
                  size: 16,

                  color: {
                     background: "#54c5d8",
                     border: "#14788a",
                  },
               },

               function: {
                  title: (node) => {
                     return [
                        "node_type: Repeat",
                        `assembly: ${
                           node.properties.assembly ?? ""
                        }`,
                        `gen_start: ${
                           node.properties.gen_start ?? ""
                        }`,
                        `gen_end: ${
                           node.properties.gen_end ?? ""
                        }`,
                        `gen_strand: ${
                           node.properties.gen_strand ?? ""
                        }`,
                     ].join("<br>");
                  },
               },
            },
         },

         DatabaseMatch: {
            label: "display_name",

            [NeoVis.NEOVIS_ADVANCED_CONFIG]: {
               static: {
                  shape: "dot",
                  size: 20,

                  color: {
                     background: "#a8cf67",
                     border: "#5f8f21",
                  },
               },

               function: {
                  title: (node) => {
                     return [
                        "node_type: DatabaseMatch",
                        `db: ${node.properties.db ?? ""}`,
                        `name: ${
                           node.properties.display_name ?? ""
                        }`,
                        `species: ${
                           node.properties.species ?? ""
                        }`,
                        `length: ${
                           node.properties.length ?? ""
                        }`,
                     ].join("<br>");
                  },
               },
            },
         },
      },

      relationships: {
         BLASTN: createRelationshipConfig("#2563eb"),
         BLASTX: createRelationshipConfig("#7c3aed"),
         BLASTP: createRelationshipConfig("#db2777"),
         TBLASTX: createRelationshipConfig("#ea580c"),
         CENSOR: createRelationshipConfig("#059669"),

         // IGOR has no sequence similarity measurements
         IGOR: createRelationshipConfig(
            "#64748b",
            false,
            130,
         ),

         // NEXT_REPEAT describes genome order rather than similarity
         NEXT_REPEAT: createRelationshipConfig(
            "#111827",
            false,
            90,
         ),
      },

      visConfig: {
         autoResize: true,

         interaction: {
            hover: true,
            multiselect: true,
            navigationButtons: true,
            keyboard: true,
         },

         nodes: {
            borderWidth: 2,

            font: {
               size: 13,
               face: "Arial",
               color: "#17202a",
            },
         },

         edges: {
            width: 1.5,

            font: {
               size: 9,
               align: "middle",
               color: "#475467",
               strokeWidth: 4,
               strokeColor: "#ffffff",
            },
         },

         physics: {
            enabled: true,
            solver: "barnesHut",

            barnesHut: {
               gravitationalConstant: -2600,
               centralGravity: 0.12,
               springConstant: 0.035,
               springLength: DEFAULT_EDGE_LENGTH,
               damping: 0.28,
               avoidOverlap: 0.6,
            },

            stabilization: {
               enabled: true,
               iterations: 1000,
               updateInterval: 25,
               fit: true,
            },
         },
      },

      initialCypher: query,
   };
}


const controls =
   document.getElementById("controls");

const runQueryButton =
   document.getElementById("run-query");

const statusElement =
   document.getElementById("status");

const queryElement =
   document.getElementById("cypher-query");

const visualizationElement =
   document.getElementById("viz");


controls.addEventListener("submit", (event) => {
   // Prevent the form from reloading index.html
   event.preventDefault();

   const serverUrl =
      document.getElementById("server-url").value.trim();

   const query = queryElement.value.trim();

   if (!serverUrl || !query) {
      statusElement.textContent =
         "Server URL and Cypher are required";

      return;
   }

   statusElement.textContent =
      "Connecting to Neo4j and loading the graph";

   // Remove an earlier visualization before reconnecting
   visualizationElement.replaceChildren();

   const config = buildConfig(
      serverUrl,
      query,
   );

   // The browser bundle exposes the class as NeoVis.default
   neoViz = new NeoVis.default(config);

   // Report the number of records returned by Neo4j
   neoViz.registerOnEvent(
      NeoVis.NeoVisEvents.CompletionEvent,
      (event) => {
         statusElement.textContent =
            `Graph loaded: ${event.recordCount} records`;
      },
   );

   // Display connection and Cypher errors on the page
   neoViz.registerOnEvent(
      NeoVis.NeoVisEvents.ErrorEvent,
      (event) => {
         statusElement.textContent =
            `Neo4j error: ${event.error.message}`;

         console.error(event.error);
      },
   );

   neoViz.render();
});


runQueryButton.addEventListener("click", () => {
   if (neoViz === null) {
      statusElement.textContent =
         "Connect to Neo4j before running a query";

      return;
   }

   const query = queryElement.value.trim();

   if (!query) {
      statusElement.textContent =
         "The Cypher query cannot be empty";

      return;
   }

   statusElement.textContent =
      "Loading the selected graph";

   // The completion or error event updates the final status
   neoViz.renderWithCypher(query);
});