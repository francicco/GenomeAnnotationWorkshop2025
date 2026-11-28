# Prediction of Protein Coding Genes using the BRAKER pipeline
`BRAKER` is a fully automated pipeline that generates a training set of gene which is then used to with `GeneMark-ES/ET/EP/ETP` and `AUGUSTUS`. It uses both evidence-based information from both RNA-Seq experiments and/or protein homology.

But it can also used to obtain good gene prediction accuracy in the absence of proteins from closely related species and RNA-Seq data.

In this step, you will leverage RNAseq data mapped in the previous step and protein mapping here to execute (I should say simulate) a BRAKER analysis. The whole pipeline can be quite slow, depending on the amount of data and the size of the genome you want to annotate. Here you will try to execute a run but you won't be able to finish it.
But, don't worry I'll provide a pre-run analysis that you can explore and use for the next steps of the annotation pipeline.

## Beginning of the pipeline to predict protein-coding genes with `BRAKER4`:
In this exercise we give BRAKER4 a genome, short-read/long-read RNA alignments and a protein FASTA. Providing both kinds of evidence selects **ETP mode**. GeneMark-ETP uses the evidence to predict genes and identify training models. AUGUSTUS trains on those models and predicts genes with evidence hints. `TSEBRA` combines and filters the two sets of predictions. `BRAKER4` runs these steps through `Snakemake` and prepares the annotation and quality reports. [Upstream BRAKER4 guide](https://github.com/Gaius-Augustus/BRAKER4/blob/v0.8.0-beta/README.md#running-braker4)

## 1. Get the workshop inputs and software
Start in the species directory created in the [mapping lesson](../1.Mapping/1.MappingStep.md), with the variables from [workshop setup](../0.VariableSetting.md). This exercise uses one chromosome. If you adapt it to a full genome, use a full-genome FASTA, its matching soft-masked FASTA and a full-genome BAM together. Keep that run in a separate directory.
There are verious strategies (see `BRAKER4` or `EviAnn` ReadMes), we going to keep in simple by simply download `Swiss prot DB.`

If you haven't done it already you can download the fasta file:
```bash
wget ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
```

Move `uniprot_sprot.fasta.gz` to your `$DATADIR` and unpack the `gz` file:
```bash
cp uniprot_sprot.fasta.gz $DATADIR
gunzip uniprot_sprot.fasta.gz
```
Also, there is a version in `$DATADIR`.

We provide the following paths and resource values. Use absolute paths without spaces.

| Variable | What to set |
| --- | --- |
| `BRAKER4DIR`, `BRAKER4_SNAKEMAKE` | BRAKER4 checkout and the path to its Snakemake executable |
| `MASKEDCHR` | Soft-masked version of `$CHR`, with the same sequence IDs, lengths and bases apart from letter case |
| `BRAKER_PROTEINS` | Plain amino-acid FASTA with multiple homologs per protein family. The OrthoDB plant partition is one option for Arabidopsis. Keep the target reference annotation for evaluation. |
| `BR4_BUSCO_CACHE` | Shared cache containing `lineages/$BUSCODB/dataset.cfg` and the full lineage dataset for BUSCO and compleasm |
| `THREADS`, `BR4_MEM_MB`, `BR4_TIME` | CPUs, memory in MB and Slurm wall time agreed for the workshop |

For the supported container route, the example targets **BRAKER4 v0.8.0-beta** on x86-64 Linux. The instructor can use the tagged Pixi environment, load Apptainer or Singularity and set `BR4_CONTAINER_CACHE` to the prepared image cache. Verify image and lineage access from a compute node before class. On a site such as BluePebble where containers are unavailable, use the instructor-prepared native checkout and environment described in step 3. [Installation and offline datasets](https://github.com/Gaius-Augustus/BRAKER4/blob/v0.8.0-beta/README.md#installation)

## 2. Set up your BRAKER4 run

### 2a. Find the input files

Start in the species directory where you ran the mapping exercise. Save the paths you will use in the next steps.

```bash
WORKSHOPDIR=$PWD
BR4SAMPLE=${SPECIES}_${CHRNAME}_braker4
BR4RUN=$WORKSHOPDIR/BRAKER4.$SPECIES.$CHRNAME
RNABAM=$WORKSHOPDIR/$SPECIES.RNA.$CHRNAME.Aligned.sortedByCoord.out.bam

ls -lh "$CHR" "$MASKEDCHR" "$BRAKER_PROTEINS" "$RNABAM"
samtools quickcheck -v "$RNABAM"
```

Check that `ls` lists all four inputs. A successful BAM quick check prints nothing. Use the merged BAM from the mapping lesson. STAR's `--outSAMstrandField intronMotif` option adds the `XS` splice-strand tags for this exercise.

### 2b. Write `samples.csv`

Create a fresh run directory. If it already exists, choose a new name for `BR4RUN` before continuing.

```bash
mkdir "$BR4RUN" && cd "$BR4RUN"
```

Copy the two-line table below. The first line names the columns. The second line supplies the paths for your sample. The consecutive commas leave the unused evidence fields empty.

```bash
cat > samples.csv <<EOF
sample_name,genome,genome_masked,protein_fasta,bam_files,fastq_r1,fastq_r2,sra_ids,varus_genus,varus_species,isoseq_bam,isoseq_fastq,busco_lineage,reference_gtf
$BR4SAMPLE,$CHR,$MASKEDCHR,$BRAKER_PROTEINS,$RNABAM,,,,,,,,$BUSCODB,
EOF

cat samples.csv
```

Find the `protein_fasta` and `bam_files` columns. Supplying a file in both columns selects **ETP mode**, which uses RNA and protein evidence together.

### 2c. Write `config.ini`

Copy the workshop settings below. `busco_download_path` points to the lineage cache. The last two lines give BRAKER4 the CPU and memory settings supplied for this exercise. BUSCO will assess completeness, and `no_cleanup = 1` keeps the intermediate files for inspection. In the tagged release, `auto_mode_fallback = 0` keeps the exercise in ETP mode if training fails. [Configuration template](https://github.com/Gaius-Augustus/BRAKER4/blob/v0.8.0-beta/config.ini.example)

```bash
cat > config.ini <<EOF
[paths]
samples_file = samples.csv
augustus_config_path = augustus_config
busco_download_path = $BR4_BUSCO_CACHE

[PARAMS]
auto_mode_fallback = 0
use_compleasm_hints = 0
run_best_by_compleasm = 0
skip_busco = 0
run_ncrna = 0
run_omark = 0
no_cleanup = 1

[fantasia]
enable = 0

[SLURM_ARGS]
cpus_per_task = $THREADS
mem_of_node = $BR4_MEM_MB
EOF
```

<details>
<summary>Instructor preflight checks for the supplied data</summary>

Run these checks before class, from the species directory with the same variables as step 2a. They check the lineage cache, BAM sort order, sequence IDs and lengths, soft-masking, splice-strand tags, and protein FASTA format.

```bash
RNABAM=$PWD/$SPECIES.RNA.$CHRNAME.Aligned.sortedByCoord.out.bam

(
  set -euo pipefail
  test -s "$CHR"
  test -s "$MASKEDCHR"
  test -s "$BRAKER_PROTEINS"
  test -s "$BR4_BUSCO_CACHE/lineages/$BUSCODB/dataset.cfg"
  samtools quickcheck -v "$RNABAM"
  samtools view -H "$RNABAM" | awk '
    /^@HD/ && /[[:space:]]SO:coordinate([[:space:]]|$)/ { sorted=1 }
    END { if (!sorted) { print "BAM must be coordinate sorted" > "/dev/stderr"; exit 1 } }
  '

  # Check that the BAM and the two FASTAs use the same sequence IDs and lengths.
  sq_table() {
    awk '$1=="@SQ" {
      for (i=2; i<=NF; i++) {
        if ($i ~ /^SN:/) name=substr($i,4)
        if ($i ~ /^LN:/) len=substr($i,4)
      }
      print name, len
    }' | LC_ALL=C sort
  }
  genome_dict=$(samtools dict "$CHR" | sq_table)
  mask_dict=$(samtools dict "$MASKEDCHR" | sq_table)
  bam_dict=$(samtools view -H "$RNABAM" | sq_table)
  if [[ -z "$genome_dict" || "$genome_dict" != "$mask_dict" || "$genome_dict" != "$bam_dict" ]]; then
    echo "Genome, masked genome and BAM sequence IDs or lengths differ." >&2
    exit 1
  fi
  awk '!/^>/ && /[acgt]/ { masked=1; exit } END { exit !masked }' "$MASKEDCHR" ||
    { echo "No lowercase A/C/G/T bases found in the masked genome." >&2; exit 1; }
  samtools view -F 2308 "$RNABAM" | awk '
    $6 ~ /N/ {
      spliced++
      for (i=12; i<=NF; i++) {
        if ($i ~ /^XS:A:[+-]$/) { tagged++; break }
      }
    }
    END {
      printf "%d of %d primary spliced alignments carry XS tags.\n", tagged, spliced
      if (!tagged) exit 1
    }
  ' || { echo "Check the BAM or remap with STAR intronMotif output." >&2; exit 1; }

  # Scan the complete protein file. A .fasta extension alone cannot verify it.
  LC_ALL=C awk '
    { sub(/\r$/, "") }
    /^>/ { if (records && !bases) exit 1; records++; bases=0; next }
    NF { if (!records || $0 !~ /^[A-Za-z*]+$/) exit 1; bases+=length($0) }
    END { if (!records || !bases) exit 1 }
  ' "$BRAKER_PROTEINS" ||
    { echo "Protein evidence must be a plain, nonempty amino-acid FASTA." >&2; exit 1; }
)
```

</details>


## 3. Dry-run and submit to Slurm

The same launcher previews the workflow and runs it inside one Slurm allocation. On a container host, load the site’s container module if needed and use `BRAKER4_EXECUTION=container` (the default). The example binds the workshop, code and lineage directories. Add the directories containing any inputs or caches outside those roots.

On BluePebble, export `BRAKER4_EXECUTION=native` and `BRAKER4_NATIVE_SETUP=/absolute/path/to/native-setup.sh` first. Use the instructor’s adapted checkout for `BRAKER4DIR` and the native Snakemake executable for `BRAKER4_SNAKEMAKE`. The setup script must load the instructor’s native tool paths and dependencies in the batch shell. The commands below use the same CSV and configuration in either environment.

```bash
export BRAKER4DIR BRAKER4_SNAKEMAKE THREADS
export BR4_CONTAINER_CACHE
export BR4_BINDS="${BR4_BINDS:-$WORKSHOPDIR,$DATADIR,$BRAKER4DIR,$BR4_BUSCO_CACHE}"
cd "$BR4RUN"

cat > run_braker4.sh <<'BASH'
#!/usr/bin/env bash
set -euo pipefail

case "${1:-}" in
    --dry-run) cores=$THREADS ;;
    "") cores=${SLURM_CPUS_PER_TASK:?Submit this script with sbatch} ;;
    *) echo "Usage: run_braker4.sh [--dry-run]" >&2; exit 2 ;;
esac

workflow_args=(--snakefile "$BRAKER4DIR/Snakefile" --cores "$cores"
               --rerun-incomplete --printshellcmds --latency-wait 120)
case "${BRAKER4_EXECUTION:-container}" in
    container)
        workflow_args+=(--use-singularity --singularity-prefix "$BR4_CONTAINER_CACHE"
                       --singularity-args "--bind $BR4_BINDS")
        ;;
    native)
        source "${BRAKER4_NATIVE_SETUP:?Set the instructor-provided native setup script}"
        ;;
    *) echo "Choose container or native for BRAKER4_EXECUTION." >&2; exit 2 ;;
esac

export BRAKER4_CONFIG="$PWD/config.ini"
export AUGUSTUS_CONFIG_PATH="$PWD/augustus_config"

exec "$BRAKER4_SNAKEMAKE" "${workflow_args[@]}" "$@"
BASH

bash run_braker4.sh --dry-run
```

The dry run should list **Mode: ETP**, both evidence types and the `run_genemark_etp` rule. It checks the planned jobs and input paths. The instructor should complete a compute-node run on the teaching dataset and stage its results before class. When the preview looks correct, add your site's Slurm account or partition arguments if required and submit:

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task="$THREADS" \
    --mem="${BR4_MEM_MB}M" --time="$BR4_TIME" \
    --job-name="$BR4SAMPLE" --output='slurm-%j.out' run_braker4.sh
```

If the job fails, open the failed rule’s own log under `logs/$BR4SAMPLE/`. For GeneMark-ETP, start with `genemark_etp/genemark_etp.log`. Resubmit from the same directory after fixing a software or resource problem. If you change the biological inputs, use a new run directory so GeneMark cannot reuse a cached copy of the old evidence. If training on one chromosome provides too few models, or the run takes longer than the class, continue with the instructor’s completed BRAKER4 results for that chromosome.

<details>
<summary>Instructor notes for native BluePebble runs</summary>

The BluePebble trial used an adapted checkout of `6a5ee165` with native AUGUSTUS, GeneMark-ETP and TSEBRA paths. It reached coding predictions, then stopped in the gene support and UTR rules. Verify these steps before teaching with this setup. Both rules import `intervaltree`. Check the import with the same Python they use and inspect the individual rule logs to diagnose any remaining failure. [Gene support dependency](https://github.com/Gaius-Augustus/BRAKER4/blob/6a5ee16591a0a15872aa838d9dee68e54f614ee0/scripts/gene_support_summary.py#L27), [UTR dependency](https://github.com/Gaius-Augustus/BRAKER4/blob/6a5ee16591a0a15872aa838d9dee68e54f614ee0/scripts/stringtie2utr.py#L19)

An instructor setup script for the prepared installation can use the paths below. Substitute the actual paths and load any site-specific modules in this script.

```bash
BR4_ENV=/absolute/path/to/braker4-native
BR4_GENEMARK=/absolute/path/to/GeneMark-ETP
BR4_AUGUSTUS=/absolute/path/to/Augustus

export GENEMARK_PATH="$BR4_GENEMARK/bin"
export AUGUSTUS_BIN_PATH="$BR4_AUGUSTUS/bin"
export AUGUSTUS_SCRIPTS_PATH="$BR4_AUGUSTUS/scripts"
export PATH="$GENEMARK_PATH:$BR4_ENV/bin:$AUGUSTUS_BIN_PATH:$AUGUSTUS_SCRIPTS_PATH:$BR4_GENEMARK/tools:$PATH"
export PERL5LIB="$BR4_ENV/lib/perl5${PERL5LIB:+:$PERL5LIB}"
export PYTHONNOUSERSITE=1
"$BR4_ENV/bin/python" -s -c 'from intervaltree import IntervalTree, Interval'
```

</details>

## 4. Inspect the results and hand them to the next lesson

Check the completion marker, the final GFF3, the protein FASTA and the BUSCO/compleasm summaries. Use a genome browser to inspect several predictions alongside the mapped reads. For BUSCO comparisons, use the same lineage release and comparable inputs. Genome and protein modes evaluate different inputs. [BRAKER4 outputs](https://github.com/Gaius-Augustus/BRAKER4/blob/v0.8.0-beta/README.md#output-of-braker4)

```bash
(
  set -euo pipefail
  BR4RESULTS=$BR4RUN/output/$BR4SAMPLE/results
  test -f "$BR4RESULTS/.done"
  test -s "$BR4RESULTS/braker.gff3.gz"
  test -s "$BR4RESULTS/braker.aa.gz"
  gzip -t "$BR4RESULTS/braker.gff3.gz" "$BR4RESULTS/braker.aa.gz"
  gzip -cd "$BR4RESULTS/braker.gff3.gz" > "$WORKSHOPDIR/$SPECIES.braker4.$CHRNAME.gff3"
  gzip -cd "$BR4RESULTS/braker.aa.gz" > "$WORKSHOPDIR/braker4.aa.fasta"
)
```

Back in the species directory, set `BRAKERGTF` for the later exercises and, if a reference is available, compare their gene models:

```bash
cd "$WORKSHOPDIR"
export BRAKERGTF="$WORKSHOPDIR/$SPECIES.braker4.$CHRNAME.gff3"
mikado util stats "$BRAKERGTF" > Braker4.stats
if [[ -s "${ANNREF:-}" ]]; then
    mikado compare -r "$ANNREF" -p "$BRAKERGTF" -o Braker4VsRef
fi
```

To make the alignment-coverage table used in the [Trinity](../3.DeNovoAnnotation/DeNovoTrinity.md) and [short-read](../4.AbInitioAnnotation/1.ShortReadAnnotation.md) exercises, use the workshop Swiss-Prot FASTA and Trinity's `analyze_blastPlus_topHit_coverage.pl`:

```bash
if [[ ! -s "$SWISSPROTDB.dmnd" ]]; then
    diamond makedb --in "$SWISSPROTDB.fasta" --db "$SWISSPROTDB"
fi
sed '/^>/!s/[.*]$//' braker4.aa.fasta > braker4.aa.diamond.fasta
diamond blastp --ultra-sensitive --max-target-seqs 1 --threads "$THREADS" \
    --query braker4.aa.diamond.fasta --outfmt 6 --db "$SWISSPROTDB" \
    --evalue 1e-5 --out braker4.aa.out.outfmt6
analyze_blastPlus_topHit_coverage.pl \
    braker4.aa.out.outfmt6 braker4.aa.diamond.fasta "$SWISSPROTDB.fasta"
awk 'BEGIN { OFS="\t" } NR==1 { sub(/^#/, ""); print "Annotation",$0; next }
     { print "BRAKER4",$0 }' braker4.aa.out.outfmt6.w_pct_hit_length \
    > braker4.aa.out.outfmt6.w_pct_hit_length.tsv
```


Now run `BRAKER`:
```bash
braker.pl --threads $THREADS \
  --workingdir=. --alternatives-from-evidence=true --crf \
  --nocleanup --species=${SPECIES}_$CHRNAME --softmasking \
  --genome=$CHR --gff3 --hints=$SPECIES.MiniProt.hints.gff \
  --AUGUSTUS_ab_initio -grass --verbosity=4 \
  --bam=$SPECIES.RNA.$CHRNAME.Aligned.sortedByCoord.out.bam 
```

Note: you can attempt to use `--UTR=on` or `--addUTR=on`, in some version they suggest not to use it... 

Now the run has finished you can check the quality of it, for example asking if enough core genes (`BUSCO`) have been predicted and if there's room for improvement.
Running `BUSCO` on the genome AND on the annotation can give you an idea how efficient the annotation method you're using is performing. In theory you want to approach the values found with `BUSCO -m genome`

Now extract amino-acid sequences from the `BRAKER` annotation:
```bash
gffread $BRAKERGTF -g $CHR -y braker_utr.aa.fasta
```

... and run `BUSCO -m protein`:
```bash
busco -f -i braker_utr.aa.fasta --cpu $THREADS -m prot -l $BUSCODIR/$BUSCODB --out run_braker_utr.aa.$BUSCODB 
```

Alternatively you can use `compleasm`:
```bash
compleasm protein -t$THREADS -l $BUSCODB -p braker_utr.aa.fasta -o $SPECIES.BrakerAA.Busco.$BUSCODB
```

Let's have a look at the fragmentation of the genes! One way to do it would be to blast our set of proteins to a reference DB and check the distribution of alignment.
First we have to build the index for `diamond` using the subcommand `makedb`.
```bash
diamond makedb --in $SWISSPROTDB.fasta --db ./uniprot_sprot
```

Now we are ready to `blastp` our proteome.
```bash
sed -i.BK 's/\.$//' braker_utr.aa.fasta

diamond blastp  --ultra-sensitive --max-target-seqs 1 --threads $THREADS --query braker_utr.aa.fasta --outfmt 6 --db $SWISSPROTDB \
	--evalue 1e-5 --out braker_utr.aa.out.outfmt6
```

We can then compute the X% length against the best hits. We can also use the final tsv file to make a plot of the distribution on the frequency of X%.
```bash
analyze_blastPlus_topHit_coverage.pl braker_utr.aa.out.outfmt6 braker_utr.aa.fasta ${SWISSPROTDB}.fasta
sed 's/^/Braker\t/' braker_utr.aa.out.outfmt6.w_pct_hit_length > braker_utr.aa.out.outfmt6.w_pct_hit_length.tsv
sed -i '1s/^Braker\t#/#Annotation\t/' braker_utr.aa.out.outfmt6.w_pct_hit_length.tsv
```
Note: you can also try with `AnalyseTopHitCoverage.py` if give extra columns: `pct_query_len_aligned`, `pct_aln_ratio_q_t`.

In case you already have a reference annotation you can compare it with the `BRAKER` output, to see how the analysis performed.
In normal circumstances, you won't have an annotation. So in this case we're using this step to show you the limitations of each step of the pipeline.

The comparison can be done with a sub-program of `mikado`, `mikado compare` to obtain all the stats. You can also use the comparison to compare the different steps of your pipeline.
```bash
mikado compare -r $ANNREF -p $BRAKERGTF -o BrakerVsRef 2> BrakerVsRef.errors.log
cat BrakerVsRef.stats
```

`Mikado util` instead extracts multiple pieces of information from your annotation. Execute it a have a look.
```bash
mikado util stats $BRAKERGTF > Braker_UTR.stats
cat Braker_UTR.stats
```

Well done, the `BRAKER` step is complete!!!

