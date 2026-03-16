# Deep Annotation Pipeline: Illuminating Genomic Dark Matter
## Technical Documentation (Version 2.0)

### Overview
This pipeline resolves "genomic dark matter" (divergent, unannotated coding loci) in the Sea Lamprey genome by decoupling **Syntactic Gene Discovery** (using genomic foundation models) from **Semantic Orthology Assignment** (using protein language models).

---

## Phase 1: Syntactic Gene Discovery (The "Where")

### 1A. Genome Preparation
*   **Input**: `genome.fasta`
*   **Process**:
    1.  **RepeatModeler2**: Build de novo library (`-LTRStruct`).
    2.  **RepeatMasker**: Soft-masking (`-xsmall`) to preserve context for LMs.
*   **Output**: `genome.softmasked.fasta`

### 1B. Hybrid Structural Prediction
Two parallel tracks maximize sensitivity (Evo2) and specificity (BRAKER3).

#### Track 1: Evidence-Based (BRAKER3)
*   **Input**: Soft-masked Genome + Vertebrate Proteins (`proteins.clean.fasta`).
*   **Model**: BRAKER3 (GeneMark-ETP + AUGUSTUS).
*   **Method**: Iterative self-training using protein homology hints.
*   **Output**: `braker.gtf` (High precision, low sensitivity for orphans).

#### Track 2: Ab Initio (Evo2)
*   **Input**: Raw Genomic DNA (131kb context window).
*   **Model**: Evo2 (7B parameter Genomic Language Model).
*   **Method**: Zero-shot gene prediction based on DNA syntax.
*   **Correction Logic**:
    *   **Problem**: Raw Evo2 merges adjacent genes into >1Mb artifacts.
    *   **Solution**: Custom Python script (`utils/format_evo2_gtf.py`) applies a **500bp Intergenic Gap** rule to fragment clusters.
*   **Output**: `evo2_corrected.gtf` (High sensitivity: 76,000+ loci).

---

## Phase 2: Semantic Orthology Assignment (The "What")

### 2A. Protein Embedding (ESM-2)
*   **Input**: Predicted Proteins (BRAKER + Evo2).
*   **Model**: ESM-2 (`esm2_t33_650M_UR50D`).
*   **Preprocessing**: **Stop-Codon Stripping** (`.replace('*', '')`) to preventing tokenizer crashes.
*   **Vectorization**:
    *   Extract Layer 33 Hidden States.
    *   **Mean Pooling**: Average all token vectors -> Fixed $\mathbb{R}^{1280}$ embedding.
*   **Output**: `.pt` tensor files (Checkpoint-enabled).

### 2B. Vector-Based Orthology (FAISS)
*   **Reference**: Human, Zebrafish, Elephant Shark, Octopus.
*   **Search**: FAISS (Facebook AI Similarity Search).
*   **Metric**: Cosine Similarity (L2-Normalized Inner Product).
*   **Thresholding**:
    *   **Method**: Empirical Null Distribution ($N=20,000$ random pairs).
    *   **Cutoff**: $\tau = 0.975$ (FDR < 1%).
*   **Output**: `orthologs.csv` (15,870+ rescued genes).

---

## Phase 3: Evolutionary Stratification (The "Why")

### 3A. Innovation Scoring
*   **Metric**: Delta Score ($\Delta S$)
$$ \Delta S = \text{Score}_{\text{Vert}} - \text{Score}_{\text{Invert}} $$
*   **Classification**:
    *   **Vertebrate Innovation**: High Conservation with Shark/Human, Low with Octopus.
    *   **Bilaterian Core**: High Conservation with Octopus.

---

## Data Flow for Schematic
```mermaid
graph TD
    subgraph Inputs
    G[Genome] --> M[Soft-Masking]
    P[Vertebrate Proteins]
    end

    subgraph "Phase 1: Structure"
    M --> B[BRAKER3]
    P --> B
    M --> E[Evo2-7B]
    E --> C{Correction Script}
    C -- "500bp Split" --> E_Final[Evo2 Loci]
    end

    subgraph "Phase 2: Function"
    B --> T1[Translation]
    E_Final --> T2[Translation]
    T1 --> ESM[ESM-2 Embedding]
    T2 --> ESM
    ESM -- "Stop Stripping" --> V[Vector Space]
    V --> F[FAISS Search]
    Ref[Human/Shark/Octopus] --> F
    F -- "Cosine > 0.975" --> O[Orthologs]
    end

    subgraph "Phase 3: Evolution"
    O --> D[Delta Score]
    D --> I[Vertebrate Identify]
    end
```
