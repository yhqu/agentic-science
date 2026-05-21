# Open Targets Platform GraphQL — queries used in this skill

Reference for the GraphQL queries embedded in `scripts/query_opentargets.py`. The endpoint is `https://api.platform.opentargets.org/api/v4/graphql`, all requests are POST with `Content-Type: application/json`, and no authentication is required.

---

## Step 1 — symbol-to-Ensembl ID

Open Targets keys every target on its Ensembl gene identifier (e.g. `ENSG00000166603` for `MC4R`). Burden-test outputs typically come keyed on HGNC symbol, so the first call resolves symbol → Ensembl ID.

```graphql
query SearchGene($symbol: String!) {
  search(queryString: $symbol, entityNames: ["target"], page: {index: 0, size: 5}) {
    hits {
      id
      name
      object {
        ... on Target {
          id
          approvedSymbol
        }
      }
    }
  }
}
```

Variables:

```json
{"symbol": "MC4R"}
```

Match on `approvedSymbol` (case-insensitive) to pick the correct hit. The script keeps an alias map to handle ambiguous symbols and warns when no exact symbol match is found.

---

## Step 2 — the comprehensive target query

A single GraphQL query that returns constraint, tractability, pathways, mouse knockout phenotypes, and drugs. Doing this in one call rather than many separate queries cuts request volume by an order of magnitude and stays comfortably within the Open Targets rate envelope.

```graphql
query GeneInfo($id: String!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    approvedName
    biotype

    geneticConstraint {
      constraintType
      exp
      obs
      score
      oe
      oeLower
      oeUpper
    }

    tractability {
      modality
      label
      value
    }

    pathways {
      pathway
      pathwayId
      topLevelTerm
    }

    mousePhenotypes {
      modelPhenotypeLabel
      modelPhenotypeClasses { label }
      targetInModel
      targetInModelMgiId
    }

    drugAndClinicalCandidates {
      count
      rows {
        id
        maxClinicalStage
        drug {
          id
          name
          drugType
          mechanismsOfAction {
            rows { mechanismOfAction actionType }
          }
        }
        diseases {
          diseaseFromSource
          disease { id name }
        }
      }
    }
  }
}
```

Variables:

```json
{"id": "ENSG00000166603"}
```

---

## Step 3 — disease associations (optional)

When the workflow needs to cross-check a gene against its top diseases (for example, "what does Open Targets already link `MC4R` to?"), the script issues this query. It is optional and skipped in `--core-only` runs.

```graphql
query GeneAssociations($id: String!, $size: Int!) {
  target(ensemblId: $id) {
    approvedSymbol
    associatedDiseases(page: {index: 0, size: $size}) {
      count
      rows {
        disease { id name }
        score
        datasourceScores { id score }
      }
    }
  }
}
```

Variables:

```json
{"id": "ENSG00000166603", "size": 20}
```

---

## Interpreting key fields

### Genetic constraint

The `geneticConstraint` block exposes the gnomAD constraint metrics. Three rows per gene, one per `constraintType`:

| `constraintType` | What it measures |
|---|---|
| `lof` | Tolerance to loss-of-function variation |
| `mis` or `mis_pphen` | Tolerance to missense variation |
| `syn` | Synonymous baseline (sanity check) |

For drug-target work, the LoF observed-to-expected (`oe`) ratio is the most important field:

| LoF `oe` | Label | Interpretation |
|---|---|---|
| `> 0.6` | LoF-tolerant | Many natural LoF carriers exist; complete inhibition is plausible |
| `0.35 – 0.6` | Intermediate | Some constraint; partial inhibition is the safer hypothesis |
| `< 0.35` | LoF-intolerant | Strong selection against LoF; complete inhibition may carry serious safety risk |

### Tractability

`tractability` is a list of `{modality, label, value}` rows. Modality codes you will see in human data:

- `SM` / "Small molecule" — small-molecule druggable
- `AB` / "Antibody" — targetable with biologics, usually extracellular or secreted
- `PROTAC` — amenable to targeted protein degradation
- `OT` / "Other" — other modalities such as antisense oligonucleotides, RNA interference, gene therapy, or peptides

`value: true` indicates the gene has experimental evidence supporting that modality. Use the modality list to populate the "delivery strategy" field in gene cards.

### Pathways

Reactome pathway memberships. Each row has `pathway` (name), `pathwayId` (Reactome stable ID), and `topLevelTerm` (the high-level Reactome category — Signal Transduction, Metabolism, Immune System, etc.). The downstream pathway aggregation groups by `topLevelTerm` to build the "pathway categories by direction" figure.

### Mouse phenotypes

`modelPhenotypeLabel` describes what happens in mouse knockout models. The downstream script filters for phenotypes that match the human phenotype of interest using a keyword list (e.g. "increased body weight" matches BMI queries). Phenotype matches in the same direction as the human BETA prediction are a strong corroboration signal.

### Known drugs

Each row in `drugAndClinicalCandidates.rows[]` carries:

- `maxClinicalStage` (`0–4`) — `4 = approved`, `3 = phase III`, etc.
- `drug.mechanismsOfAction.rows[].actionType` — `INHIBITOR`, `AGONIST`, `ANTAGONIST`, `ACTIVATOR`, `MODULATOR`, etc.
- `diseases` — what the drug is approved or trialled for

The agreement test: does the existing drug's actionType match the BETA-derived direction prediction?

| Burden direction | Matching actionType | Concordance |
|---|---|---|
| Inhibit (pLoF BETA < 0) | `INHIBITOR`, `ANTAGONIST` | Strong corroboration — the genetic story is supported by the drug landscape |
| Activate (pLoF BETA > 0) | `AGONIST`, `ACTIVATOR` | Strong corroboration |
| Either | `MODULATOR` | Weak corroboration — the mechanism is direction-ambiguous |
| Either | Opposite of the prediction | Investigate — flag in the gene card and do not silently downweight |

---

## Rate limits and operational notes

- Open Targets is free and unauthenticated. Stay around 2 requests per second per IP; the script's default is 4 concurrent workers with a 0.2 s intra-gene delay, which averages well below the limit.
- Retry on HTTP 429 with exponential backoff (`1s, 2s, 4s`). The script wraps this in a 3-attempt retry block.
- Use the comprehensive `GeneInfo` query rather than splitting it into many small queries — this is the single biggest determinant of overall pipeline runtime.
- For batches over 200 genes, consider caching the response payloads — the API returns identical payloads for a given Ensembl ID within a release.
- Release versions advance every ~quarter. If you need reproducibility (clinical or publication), record the API release tag in the run log; it is available at `<https://api.platform.opentargets.org/api/v4/meta>`.

---

## Minimal Python example

```python
import time
import requests

OT_API = "https://api.platform.opentargets.org/api/v4/graphql"

def query_ot(query: str, variables: dict) -> dict:
    resp = requests.post(
        OT_API,
        json={"query": query, "variables": variables},
        timeout=30,
    )
    resp.raise_for_status()
    return resp.json()["data"]

# Resolve symbol -> Ensembl ID
hits = query_ot(SEARCH_QUERY, {"symbol": "MC4R"})["search"]["hits"]
ensembl_id = next(
    h["object"]["id"] for h in hits
    if h["object"].get("approvedSymbol", "").upper() == "MC4R"
)

time.sleep(0.5)

# Pull comprehensive target info
info = query_ot(GENE_INFO_QUERY, {"id": ensembl_id})["target"]
print(info["approvedName"])
print(info["geneticConstraint"])
print(info["tractability"])
```

The script's production implementation adds retry, alias resolution, and a per-record schema that matches the rest of the pipeline's JSON contracts.
