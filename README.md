# calcSat

To estimate how many additional reads you need to reach a target library saturation or depth.

## Installation

```bash
python3 -m pip install --upgrade calcSat
```

## Usage

### fragment mode (BAM input)

Use a BAM file that still contains duplicate reads. By default, `sample.bam` produces `sample.html` and `sample.*.tsv` in the same directory. Use `-o` to change the prefix.

```bash
# Target 80% library saturation and save sample.hist.tsv
calcSat sample.bam --mode fragment -t 4 --target 0.8

# Target 100x mean depth for mtDNA
calcSat sample.bam --mode fragment -t 4 --mt-depth 100

# Target 30x mean depth for autosomes
calcSat sample.bam --mode fragment -t 4 --autosome-depth 30
```

### hist mode (histogram input)

Reuse `sample.hist.tsv` to estimate new saturation targets without rereading the BAM.

```bash
# Compare 50%, 60%, 70% and 80% library saturation
calcSat sample.hist.tsv --mode hist --target 0.5,0.6,0.7,0.8 -o sample_re
```

With `--max-fold 0` (default), the forecast ends at the next multiple of 5 above the largest required volume. A target requiring 17.22× sets the limit to 20×. A target requiring exactly 20× sets it to 25×.

Run `calcSat -h` to see all options.

## Features

* Supports single-end, paired-end, UMI and single-cell RNA-seq libraries.
* Estimates mean depth after deduplication for autosomes, mitochondrial DNA and selected regions.
* Generates HTML and TSV reports showing the expected number of new molecules.

## Overview
![Overview of calcSat](https://raw.githubusercontent.com/0CBH0/calcSat/main/images/example.png)
