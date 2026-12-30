# calcSat

To estimate how many additional reads you need to reach a target library saturation or depth.

## Installation

```bash
python3 -m pip install --upgrade calcSat
```

## Usage

Use a BAM file that still contains duplicate reads.

```bash
# Target 80% library saturation
calcSat sample.bam --mode fragment --target 0.8 -o sample

# Target 100x mean depth for mtDNA
calcSat sample.bam --mode fragment --mt-depth 100 -o sample

# Target 30x mean depth for autosomes
calcSat sample.bam --mode fragment --autosome-depth 30 -o sample

# Show all options
calcSat -h
```

## Features

* Supports single-end, paired-end, UMI and single-cell RNA-seq libraries.
* Estimates mean depth after deduplication for autosomes, mitochondrial DNA and selected regions.
* Generates HTML and TSV reports showing the expected number of new molecules.
