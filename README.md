# Prodigal-rs

Pure Rust translation of [Prodigal](https://github.com/hyattpd/Prodigal) — a prokaryotic gene prediction tool.

Based on Prodigal commit [`c1e2d36`](https://github.com/hyattpd/Prodigal/commit/c1e2d361479cc1b18175ea79ebd8ff10411c46cb) (v2.6.3).

**More work is needed for this translation to be pure Rust**

* 2026-07-07 - RSS fix
* 2026-05-26 - new audit. only improved performance, now on par or faster
* 2026-05-16 - docstrings
* 2026-05-11 - Added batch mode to reduce memory allocations
* 2026-05-10 - 4 bugs fixed in a renewed audit
* 2026-04-23 - Code is ready for testing on real data, but stay vigilant for remaining errors. Compare with regular Prodigal on your data before considering this as a replacement. 
* This translation is only marginally faster than the original

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Installation

```bash
cargo install prodigal-rs
```

Or build from source:

```bash
cargo build --release
```

## Library usage

```toml
[dependencies]
prodigal-rs = "0.3"
```

### Metagenomic mode (simplest)

Predict genes using pre-trained models — no training step needed:

```rust
use prodigal_rs::predict_meta;

fn main() -> Result<(), prodigal_rs::ProdigalError> {
    let sequence = b"ATGCGATCGATCGATCG...";
    let genes = predict_meta(sequence)?;

    for gene in &genes {
        println!(
            "{}-{} ({}) score={:.1} conf={:.1}%",
            gene.begin, gene.end, gene.strand, gene.score, gene.confidence
        );
    }
    Ok(())
}
```

### Single genome mode

Train on the genome first, then predict on individual contigs:

```rust
use prodigal_rs::{train, predict};

fn main() -> Result<(), prodigal_rs::ProdigalError> {
    // Train on the full genome (>= 20,000 bp required)
    let genome = std::fs::read("genome.fasta")?;
    let training = train(&genome)?;

    // Predict genes on each contig using the trained model
    let contig = b"ATGCGATCGATCG...";
    let genes = predict(contig, &training)?;

    for gene in &genes {
        println!(
            "{}-{} {} {} gc={:.3}",
            gene.begin, gene.end, gene.strand, gene.start_codon, gene.gc_content
        );
    }

    // Save/load training for later reuse
    training.save("genome.trn")?;
    let training = prodigal_rs::TrainingData::load("genome.trn")?;

    Ok(())
}
```

### Batch processing (parallel)

For processing many sequences, `MetaPredictor` caches the 50 models and evaluates them in parallel:

```rust
use prodigal_rs::MetaPredictor;

fn main() -> Result<(), prodigal_rs::ProdigalError> {
    let predictor = MetaPredictor::new()?;

    for record in my_fasta_records {
        let genes = predictor.predict(&record.sequence)?;
        println!("{}: {} genes", record.name, genes.len());
    }
    Ok(())
}
```

To reuse an application-level Rayon pool, pass an `Arc<rayon::ThreadPool>` to the predictor. The pool should be built with the recommended worker stack size:

```rust
use std::sync::Arc;
use prodigal_rs::{MetaPredictor, META_PREDICTOR_STACK_SIZE};

fn main() -> Result<(), prodigal_rs::ProdigalError> {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(8)
            .stack_size(META_PREDICTOR_STACK_SIZE)
            .build()
            .expect("failed to build Rayon pool"),
    );

    let predictor = MetaPredictor::with_thread_pool(pool)?;
    let genes = predictor.predict(b"ATGCGATCG...")?;
    println!("{} genes", genes.len());
    Ok(())
}
```

### Custom configuration

```rust
use prodigal_rs::{predict_meta_with, ProdigalConfig};

fn main() -> Result<(), prodigal_rs::ProdigalError> {
    let config = ProdigalConfig {
        translation_table: 4,    // Mycoplasma genetic code
        closed_ends: true,       // No genes running off edges
        ..Default::default()
    };

    let genes = predict_meta_with(b"ATGCGATCG...", &config)?;
    Ok(())
}
```

### Gene prediction results

Each `PredictedGene` contains:

| Field | Type | Description |
|-------|------|-------------|
| `begin` | `usize` | 1-indexed start position |
| `end` | `usize` | 1-indexed end position (inclusive) |
| `strand` | `Strand` | `Forward` or `Reverse` |
| `start_codon` | `StartCodon` | `ATG`, `GTG`, `TTG`, or `Edge` |
| `partial` | `(bool, bool)` | Left/right partial (runs off edge) |
| `rbs_motif` | `String` | RBS motif (e.g. "AGGAG" or "None") |
| `rbs_spacer` | `String` | RBS spacer distance |
| `gc_content` | `f64` | GC content of the gene |
| `confidence` | `f64` | Confidence score (50-100) |
| `score` | `f64` | Total score |
| `cscore` | `f64` | Coding potential score |
| `sscore` | `f64` | Start score |
| `rscore` | `f64` | RBS score |
| `uscore` | `f64` | Upstream composition score |
| `tscore` | `f64` | Start codon type score |

## CLI usage

`prodigal-rs` accepts the main lowercase flags from the original `prodigal`:

```bash
# Single genome, GenBank output
prodigal-rs -i genome.fasta -o genes.gbk

# Metagenomic mode, GFF output with protein translations
prodigal-rs -i contigs.fasta -p meta -f gff -o genes.gff -a proteins.faa

# All outputs at once
prodigal-rs -i genome.fasta -o genes.gff -f gff -a proteins.faa -d genes.fna -s starts.txt

# Generate and reuse a training file
prodigal-rs -i genome.fasta -t genome.trn
prodigal-rs -i genome.fasta -t genome.trn -o genes.gbk
```

Supports gzip-compressed input files transparently. Exact CLI compatibility is still pending; see the audit notes above.

## Testing

```bash
# Build the C binary first (needed only for comparison tests)
cd Prodigal && make && cd ..

cargo test
```

49 default tests currently cover: the high-level API (metagenomic prediction, single-genome training + prediction, training save/load, error handling, custom config), byte-identical CLI output vs the original C binary across selected output formats and flag combinations, and struct layout verification.

The comparison test target also includes larger real-data parity checks marked `#[ignore]` so the default suite stays fast. These run full-size sibling-repo fixtures without truncation and compare C and Rust outputs byte-for-byte:

```bash
cargo test --test compare_outputs -- --ignored full_single
cargo test --test compare_outputs -- --ignored full_meta
```

The latest local release check also ran:

```bash
cargo clippy --all-targets -- -D warnings
cargo package --allow-dirty
```

## Performance

Local release-build comparison against the bundled original C `Prodigal/prodigal`, using `/usr/bin/time -f "%e %M"` on real FASTA inputs already present in the workspace. Three-run cases report median wall time. These are evaluation benchmarks only; they are not meant as a general performance claim across environments.

Original benchmark baseline: Prodigal v2.6.3 at commit `c1e2d361479cc1b18175ea79ebd8ff10411c46cb`.

Detailed commands and per-trial rows for the current rerun are staged in `benchmarks/prodigal.tsv` in the presentation repo.

| Dataset | Mode | Input | C wall | Rust wall | Rust/C | C max RSS | Rust max RSS | Rust/C RSS |
|-------|------|------:|------:|---------:|------:|----------:|-------------:|-----------:|
| `prokka genome` | `single` | 6.7 MB | 13.37 s | 8.61 s | 0.64x | 172920 KB | 174400 KB | 1.01x |
| `prokka genome` | `meta` | 6.7 MB | 58.01 s | 37.31 s | 0.64x | 127712 KB | 111680 KB | 0.87x |
| `prokka plasmid` | `single` | small | 0.08 s | 0.05 s | 0.63x | 4480 KB | 5760 KB | 1.29x |
| `prokka plasmid` | `meta` | small | 0.26 s | 0.17 s | 0.65x | 43200 KB | 33280 KB | 0.77x |

Current memory note: after switching the CLI work buffers to reserve node/gene storage without eagerly zeroing the full capacity, peak RSS is now roughly at parity with the bundled C binary on the full single-genome run (1.01x Rust/C) and lower than C on the measured metagenomic runs (0.87x on the full genome, 0.77x on the plasmid). Tiny single-genome inputs still show a small fixed Rust overhead (1.29x here), but the previous large fixed RSS floor has been removed.

## License

GPL-3.0 (same as the original Prodigal).

## Citing

Please cite the original software

> Hyatt, D., Chen, GL., LoCascio, P.F. et al. Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics 11, 119 (2010). doi:10.1186/1471-2105-11-119.

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029
