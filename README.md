# calcSat

calcSat estimates how many additional reads or read pairs you need to reach a target library saturation or mean depth.

## Installation

Run this command from the project directory with Python 3.6 or later.

```bash
python3 -m pip install .
```

## Usage

Use a BAM file that still contains duplicate reads.

```bash
# Target 80% library saturation
calcSat sample.bam --mode fragment --target 0.8 -o sample

# Show all options
calcSat -h
```

## Features

* Supports single-end, paired-end, UMI and single-cell RNA-seq libraries.
* Estimates mean depth after deduplication for autosomes, mitochondrial DNA and selected regions.
* Generates HTML and TSV reports showing the expected number of new molecules.
