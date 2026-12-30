#!/usr/bin/env python3
"""Estimate library saturation, depth, and additional sequencing."""

import argparse
import csv
import html
import marshal
import math
import re
import shlex
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
from functools import lru_cache
from itertools import repeat
from pathlib import Path

try:
    from math import sumprod
except ImportError:  # Python before 3.12
    from operator import mul

    def sumprod(a, b):
        return sum(map(mul, a, b))


__version__ = "1.1.3"
VERSION_BANNER = f"calcSat {__version__}"
AUTO_FOLD_STEP = 5
VOLUME_FOLDS = (1, 1.1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 10)


class CalcSatParser(argparse.ArgumentParser):
    """Show the release above the command syntax in help and usage errors."""

    def format_usage(self):
        return f"{VERSION_BANNER}\n\n{super().format_usage()}"

    def format_help(self):
        return f"{VERSION_BANNER}\n\n{super().format_help()}"

    def format_command(self, args, **defaults):
        """Build a copyable command from the parsed, non-default settings."""
        source = args.input.as_posix()
        parts = ["calcSat", "./" + source if source.startswith("-") else source, "--mode", args.mode]
        short_flags = {"out": "-o", "threads": "-t", "quiet": "-q"}
        for name, value in vars(args).items():
            if name in ("input", "mode") or value == defaults.get(name, self.get_default(name)):
                continue
            flag = short_flags.get(name, "--" + name.replace("_", "-"))
            if value is True:
                parts.append(flag)
                continue
            if name in ("tags", "target", "mt_rescue"):
                value = ",".join(map(str, value))
            # Repeated options such as --region need one flag per value.
            items = value if isinstance(value, list) else [value]
            for item in items:
                if isinstance(item, float) and item.is_integer():
                    item = int(item)
                text = item.as_posix() if isinstance(item, Path) else str(item)
                if text.startswith("-"):
                    parts.append(f"{flag}={text}")
                else:
                    parts.extend([flag, text])
        return " ".join(shlex.quote(part) for part in parts)


def parse_targets(value, *, rescue=False):
    """Parse ordered, unique fractions. The strict (zero rescue) case is always included separately."""
    result = []
    for part in value.split(","):
        part = part.strip()
        fraction = float(part.rstrip("%"))
        if part.endswith("%") or fraction > 1:
            fraction /= 100
        if rescue and fraction == 0:
            continue
        if not 0 < fraction < 1:
            if rescue:
                raise argparse.ArgumentTypeError("The rescue fraction must be at least 0 and less than 100%.")
            raise argparse.ArgumentTypeError("Saturation must be between 0 and 100% (e.g. 0.8 or 80%).")
        if fraction not in result:
            result.append(fraction)
    return result


def rescue_fractions(text):
    return parse_targets(text, rescue=True)


def positive_depth(text):
    value = float(text.rstrip("xX×"))
    if not math.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError("Mean depth must be positive (e.g. 30 or 30x).")
    return value


def arguments(argv=None):
    parser = CalcSatParser(
        prog="calcSat" if Path(sys.argv[0]).name == "__main__.py" else None,
        description="Estimate library saturation, mean depth after deduplication and additional "
                    "sequencing needs from a BAM file that retains duplicate reads.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Example\n  calcSat sample.bam --mode fragment --target 0.8 -o result/sample")
    parser.add_argument("-V", "--version", action="version", version=VERSION_BANNER,
                        help="Show the calcSat version and exit.")
    parser.add_argument("input", type=Path, help="BAM file or a two-column frequency table for --mode hist.")
    parser.add_argument("-o", "--out", type=Path,
                        help="Output prefix (default: sample for sample.bam, in the same directory). "
                             "Overwrite matching results without prompting. Hist mode can reuse the input prefix.")
    parser.add_argument("-t", "--threads", type=int, default=1, metavar="N",
                        help="Use N threads for BAM decompression, then up to N processes for bucket "
                             "counting (default: 1). No BAM index is needed. Ignored in hist mode.")
    parser.add_argument("-q", "--quiet", action="store_true",
                        help="Suppress analysis output on stdout. Errors still go to stderr.")
    parser.add_argument("--mode", choices=["fragment", "umi", "scrna", "tags", "hist"],
                        required=True, help="Use fragment coordinates, coordinates plus UMI, single-cell RNA "
                                            "tags, custom tags or a histogram.")
    parser.add_argument("--tags", help="Comma-separated SAM tags (defaults: RX for umi, CB,UB,GX for scrna).")
    parser.add_argument("--mate", type=int, choices=[1, 2], default=1,
                        help="Mate used for tags and MAPQ. Count each pair once (default: 1).")
    parser.add_argument("--min-mapq", type=int, default=0, help="Minimum mapping quality (default: 0).")
    parser.add_argument("--exclude-contig", action="append", default=[],
                        help="Exclude a reference sequence. Repeat for multiple contigs.")
    parser.add_argument("--library", help="Use only read groups with this LB value in the BAM header.")
    parser.add_argument("--raw-reads", type=int,
                        help="Original read or read-pair count before filtering the BAM.")
    parser.add_argument("--target", type=parse_targets, default=[0.8],
                        help="Target saturation (default: 0.8). Accepts lists such as 70%%,80%%,90%%.")
    parser.add_argument("--max-fold", type=float, default=0,
                        help="Use 0 (default) to round the largest required sequencing volume up to the "
                             f"next strictly higher multiple of {AUTO_FOLD_STEP}x. For a fixed limit, use a "
                             "value greater than 1 and at most 100.")
    parser.add_argument("--model", choices=["mixture", "preseq"], default="mixture",
                        help="Use the built-in Poisson mixture (default) or external preseq lc_extrap.")
    parser.add_argument("--preseq-terms", type=int, help="Maximum number of terms for preseq (-x).")
    parser.add_argument("--buckets", type=int, default=0,
                        help="Use 0 to choose based on BAM size and threads (default), 1 to count in "
                             "memory without worker processes, or 2-256 for disk-backed partitions.")
    parser.add_argument("--tmp-dir", type=Path, help="Directory for temporary files.")
    depth = parser.add_argument_group("Mean depth after deduplication")
    depth.add_argument("--autosome-depth", "--target-autosome-depth", type=positive_depth,
                       help="Target mean autosomal depth (e.g. 30).")
    depth.add_argument("--mt-depth", "--target-mt-depth", type=positive_depth,
                       help="Target mean mitochondrial depth (e.g. 1000).")
    depth.add_argument("--region", action="append", default=[], metavar="CHR:START-END",
                       help="Use a 1-based inclusive interval for depth estimates. Repeat as needed. "
                            "Groups without intervals use their full reference lengths.")
    depth.add_argument("--bed", type=Path, help="BED file of 0-based, half-open intervals. Overlaps are merged.")
    depth.add_argument("--autosomes", help="Comma-separated autosomes (default: 1-22 and chr1-chr22).")
    depth.add_argument("--mt-contigs", help="Comma-separated mitochondrial contigs (default: M, MT, chrM, chrMT).")
    depth.add_argument("--mt-rescue", type=rescue_fractions, default=[], metavar="FRACTIONS",
                       help="In fragment mode, model recovery of a fraction of mitochondrial coverage "
                            "removed by coordinate deduplication (e.g. 0.05,0.10).")
    depth.add_argument("--no-depth", action="store_true", help="Skip depth estimates and analyze saturation only.")
    args = parser.parse_args(argv)
    default_out = args.input.with_suffix(".saturation" if args.mode == "hist" else "")
    args.out = args.out or default_out
    if not args.input.is_file():
        parser.error(f"Input file not found: {args.input}")
    if args.bed and not args.bed.is_file():
        parser.error(f"BED file not found: {args.bed}")
    if (args.no_depth or args.mode == "hist") and any((
            args.autosome_depth, args.mt_depth, args.region, args.bed,
            args.autosomes, args.mt_contigs, args.mt_rescue)):
        parser.error("Depth options require a BAM file with coordinates. Remove --no-depth or --mode hist.")
    if args.mt_rescue and args.mode != "fragment":
        parser.error("--mt-rescue requires --mode fragment and cannot be combined with tag-based deduplication.")
    if args.max_fold != 0 and not 1 < args.max_fold <= 100:
        parser.error("--max-fold must be 0 (automatic) or greater than 1 and at most 100.")
    if args.threads < 1:
        parser.error("--threads must be a positive integer.")
    if not 0 <= args.buckets <= 256 or not 0 <= args.min_mapq <= 255:
        parser.error("--buckets must be in the range 0-256 and --min-mapq in the range 0-255.")
    if args.raw_reads is not None and args.raw_reads <= 0:
        parser.error("--raw-reads must be a positive integer.")
    if args.mode == "hist" and (args.library or args.exclude_contig or args.min_mapq or args.mate != 1):
        parser.error("BAM filters cannot be applied to a histogram.")
    if args.tags is not None and args.mode in ("fragment", "hist"):
        parser.error(f"--mode {args.mode} does not use --tags.")
    default_tags = {"umi": ["RX"], "scrna": ["CB", "UB", "GX"]}.get(args.mode, [])
    args.tags = args.tags.split(",") if args.tags else default_tags
    if args.mode == "tags" and not args.tags:
        parser.error("--mode tags requires --tags.")
    if args.mode == "scrna" and len(args.tags) != 3:
        parser.error("For scrna, supply three tags in this order: cell barcode, UMI, gene ID.")
    if any(not re.fullmatch("[A-Za-z][A-Za-z0-9]", t) for t in args.tags):
        parser.error("Each SAM tag must contain a letter followed by a letter or digit.")
    if args.preseq_terms is not None and (args.model != "preseq" or args.preseq_terms < 4):
        parser.error("--preseq-terms requires --model preseq and must be at least 4.")
    if args.model == "preseq" and not shutil.which("preseq"):
        parser.error("Cannot find preseq on PATH. Install preseq or use the default --model mixture.")
    args.command = parser.format_command(args, out=default_out, tags=default_tags)
    return args


def fragment_key(read):
    """Aligned coordinates approximate independent fragments in non-UMI libraries."""
    if not read.is_paired:
        end = read.reference_end if read.is_reverse else read.reference_start
        if end is None:
            return None
        return f"{read.reference_id}:{end}:{int(read.is_reverse)}"
    if (read.mate_is_unmapped or read.next_reference_id != read.reference_id
            or read.next_reference_start < 0 or not read.template_length):
        return None
    left = min(read.reference_start, read.next_reference_start)
    strand = (read.is_reverse, read.mate_is_reverse)
    if read.reference_start > read.next_reference_start or (
            read.reference_start == read.next_reference_start and read.is_read2):
        strand = strand[::-1]
    return f"{read.reference_id}:{left}:{abs(read.template_length)}:{int(strand[0])}{int(strand[1])}"


GROUPS = {"autosome": "Autosomes", "mt": "Mitochondrial DNA"}


def merged(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        elif end > start:
            result.append((start, end))
    return tuple(result)


def region_intervals(args, lengths, mt_names):
    """Use zero-based half-open coordinates internally, including for circular mtDNA."""
    if args.bed:
        with args.bed.open(encoding="utf-8-sig") as stream:
            count = 0
            for i, line in enumerate(stream, 1):
                line = line.strip()
                if not line or line.startswith(("#", "browser ", "track ")):
                    continue
                try:
                    chrom, start, end = line.split()[:3]
                    start, end = int(start), int(end)
                except ValueError as exc:
                    raise ValueError(f"BED line {i} requires a contig name and integer start and end positions.") from exc
                yield chrom, start, end
                count += 1
            if not count:
                raise ValueError("The BED file contains no intervals.")
    for text in args.region:
        if text in lengths:
            yield text, 0, lengths[text]
            continue
        match = re.fullmatch(r"(.+):([\d,]+)-([\d,]+)", text)
        if not match:
            raise ValueError(f"Invalid region '{text}'. Use a range such as chr1:100-500 or a contig such as chrM.")
        name, first, last = match.groups()
        start, end = int(first.replace(",", "")) - 1, int(last.replace(",", ""))
        if name in mt_names and 0 < end <= start < lengths[name]:
            yield name, start, lengths[name]
            yield name, 0, end
        else:
            yield name, start, end


class DepthStats:
    """f[k] counts (molecule, reference base) pairs seen in k distinct templates."""

    def __init__(self, group, regions, scope):
        self.group, self.scope = group, scope
        self.regions = regions
        self.length = sum(b - a for intervals in regions.values() for a, b in intervals)
        self.hist = Counter()
        self.molecules = 0
        self.coord_bases = 0

    def overlap(self, tid, start, end):
        if self.scope == "full":
            return end - start
        intervals = self.regions.get(tid, ())
        i = max(0, bisect_right(intervals, (start, math.inf)) - 1)
        total = 0
        while i < len(intervals) and intervals[i][0] < end:
            a, b = intervals[i]
            total += max(0, min(b, end) - max(a, start))
            i += 1
        return total


class DepthCounter:
    def __init__(self, args, bam, excluded):
        self.groups = {}
        self.bins = {}
        self.names = bam.references
        lengths = dict(zip(bam.references, bam.lengths))
        for group, override, pattern in [
            ("autosome", args.autosomes, r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2])"),
            ("mt", args.mt_contigs, r"(?:chr)?MT?"),
        ]:
            names = ([x.strip() for x in override.split(",")] if override is not None
                     else [x for x in lengths if re.fullmatch(pattern, x, re.I)])
            full = {}
            for name in names:
                if name not in lengths:
                    raise ValueError(f"Reference sequence '{name}' is missing from the BAM header.")
                tid = bam.get_tid(name)
                if tid in excluded:
                    continue
                if tid in self.groups:
                    raise ValueError(f"Reference sequence '{name}' occurs more than once or belongs to both groups.")
                self.groups[tid] = group
                full[tid] = ((0, lengths[name]),)
            if full:
                self.bins[group] = [DepthStats(group, full, "full")]
            elif (args.autosome_depth if group == "autosome" else args.mt_depth or args.mt_rescue):
                raise ValueError(f"No contigs matched the group '{GROUPS[group]}'. Check contig names and exclusions.")
        selected = defaultdict(lambda: defaultdict(list))
        mt_ids = {tid for tid, group in self.groups.items() if group == "mt"}
        self.umi_mt_ids = mt_ids if args.mode == "umi" else set()
        mt_names = {self.names[tid] for tid in mt_ids}
        for name, start, end in region_intervals(args, lengths, mt_names):
            tid = bam.get_tid(name)
            if tid not in self.groups:
                raise ValueError(f"Contig '{name}' is outside the selected autosomal and mitochondrial groups. "
                                 "Check the names in the BAM header.")
            if not 0 <= start < end <= lengths[name]:
                raise ValueError(f"The interval on {name} is empty or out of bounds. "
                                 "Split BED intervals that cross the mitochondrial origin into two intervals.")
            selected[self.groups[tid]][tid].append((start, end))
        for group, by_tid in selected.items():
            regions = {tid: merged(spans) for tid, spans in by_tid.items()}
            self.bins[group].append(DepthStats(group, regions, "selected"))

    def describe(self, target):
        if target.scope == "full":
            return ",".join(self.names[i] for i in target.regions)
        text = []
        for tid, intervals in target.regions.items():
            for start, end in intervals:
                if len(text) == 5:
                    return ", ".join(text) + ", …"
                text.append(f"{self.names[tid]}:{start+1}-{end}")
        return ", ".join(text)

    def add_family(self, records, coordinate_only=False):
        """Sweep one molecule's aligned blocks, without allocating per-base arrays."""
        touched = set()
        for tid, start, end, copies in segments(records):
            for target in self.bins[self.groups[tid]]:
                n = target.overlap(tid, start, end)
                if not n:
                    continue
                if coordinate_only:
                    target.coord_bases += n
                else:
                    target.hist[copies] += n
                    touched.add(target)
        for target in touched:
            target.molecules += 1

    def count_bucket(self, records, hist):
        families = defaultdict(Counter)
        coordinates = defaultdict(Counter)
        for key, tid, blocks in records:
            # Merge overlapping mates in the counting worker, once per template.
            blocks = merged(blocks) if len(blocks) > 1 else tuple(blocks)
            families[key][tid, blocks] += 1
            if tid in self.umi_mt_ids:
                coordinates[key.partition("\t")[0]][tid, blocks] += 1
        for family in families.values():
            hist[sum(family.values())] += 1
            self.add_family(family)
        for family in coordinates.values():
            self.add_family(family, coordinate_only=True)

    def totals(self):
        """Return only additive counts, leaving the interval definitions in place."""
        return {(t.group, t.scope): (t.hist, t.molecules, t.coord_bases)
                for targets in self.bins.values() for t in targets}

    def merge_totals(self, totals):
        for targets in self.bins.values():
            for target in targets:
                hist, molecules, coord_bases = totals[target.group, target.scope]
                target.hist.update(hist)
                target.molecules += molecules
                target.coord_bases += coord_bases


def segments(records):
    if len(records) == 1:
        ((tid, blocks), copies), = records.items()
        for a, b in blocks:
            yield tid, a, b, copies
        return
    changes = Counter()
    for (tid, blocks), copies in records.items():
        for a, b in blocks:
            changes[tid, a] += copies
            changes[tid, b] -= copies
    active, previous = 0, 0
    for tid, position in sorted(changes):
        if active:
            yield tid, previous, position, active
        active += changes[tid, position]
        previous = position


MATE_LIMIT = 50000


def templates(bam, args, stats, groups, depth):
    """Join primary mates by RG and QNAME. Overflow into a temporary SQLite database."""
    import pysam
    pending = {}
    db = None
    with ExitStack() as stack:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                stats["secondary_or_supplementary"] += 1
                continue
            if args.library and (not read.has_tag("RG") or groups.get(read.get_tag("RG")) != args.library):
                continue
            if not read.is_paired:
                stats["unpaired"] += 1
                yield read, None
                continue
            if read.is_read1 == read.is_read2:
                raise ValueError("Each paired BAM record must have exactly one of the R1 and R2 flags set.")
            stats["read1" if read.is_read1 else "read2"] += 1
            representative = read.is_read1 == (args.mate == 1)
            if (not depth or read.reference_id not in depth.groups or read.is_unmapped
                    or read.mate_is_unmapped or read.next_reference_id != read.reference_id):
                if representative:
                    yield read, None
                continue
            if not read.query_name:
                raise ValueError("Paired-end depth analysis requires read names in the BAM file.")
            rg = read.get_tag("RG") if read.has_tag("RG") else ""
            key = rg + "\t" + read.query_name
            other = pending.pop(key, None)
            if other is None and db is not None:
                found = db.execute("SELECT sam FROM mates WHERE id=?", (key,)).fetchone()
                if found:
                    other = pysam.AlignedSegment.fromstring(found[0], bam.header)
                    db.execute("DELETE FROM mates WHERE id=?", (key,))
            if other is not None:
                if other.is_read1 == read.is_read1 or other.reference_id != read.reference_id:
                    raise ValueError(f"Read '{read.query_name}' has conflicting primary alignments in the same read group.")
                yield (read, other) if representative else (other, read)
            elif len(pending) < MATE_LIMIT:
                pending[key] = read
            else:
                if db is None:
                    tmp = stack.enter_context(tempfile.TemporaryDirectory(dir=args.tmp_dir, prefix="calcSat-mates-"))
                    db = sqlite3.connect(str(Path(tmp) / "mates.db"))
                    stack.callback(db.close)
                    db.execute("CREATE TABLE mates (id TEXT PRIMARY KEY, sam TEXT) WITHOUT ROWID")
                db.execute("INSERT INTO mates VALUES (?,?)", (key, read.to_string()))

        def leftovers():
            yield from pending.values()
            if db is not None:
                for (sam,) in db.execute("SELECT sam FROM mates"):
                    yield pysam.AlignedSegment.fromstring(sam, bam.header)

        for read in leftovers():
            stats["unmatched_ends"] += 1
            if read.is_read1 == (args.mate == 1):
                yield read, None


def scan_bam(args, stats, buckets):
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("BAM input requires pysam. Install it on Linux or in WSL.") from exc

    stats["threads"] = args.threads
    with ExitStack() as stack:
        with pysam.AlignmentFile(str(args.input), "rb", threads=args.threads) as bam:
            groups = {g["ID"]: g.get("LB") for g in bam.header.to_dict().get("RG", [])}
            libraries = set(groups.values()) - {None}
            if args.library and args.library not in libraries:
                raise ValueError(f"No read group in the BAM header has LB '{args.library}'.")
            if not args.library and len(libraries) > 1:
                raise ValueError("The BAM contains multiple libraries. Use --library to select one LB at a time.")
            excluded = {bam.get_tid(x) for x in args.exclude_contig}
            if -1 in excluded:
                raise ValueError("An --exclude-contig name is missing from the BAM header. Check the reference names.")
            depth = None if args.no_depth else DepthCounter(args, bam, excluded)
            pairs = templates(bam, args, stats, groups, depth)
            records = bam_keys(pairs, args, stats, excluded, depth)
            if buckets == 1:
                stats["bucket_workers"] = 1
                hist = Counter()
                count_records(records, depth, hist)
                return hist, depth
            tmp = stack.enter_context(tempfile.TemporaryDirectory(dir=args.tmp_dir, prefix="calcSat-"))
            jobs = write_buckets(records, buckets, Path(tmp), depth)

        # Close the BAM and its decompression threads before starting worker processes.
        workers = min(args.threads, len(jobs))
        stats["bucket_workers"] = workers
        return count_buckets(jobs, depth, workers), depth


def bam_keys(pairs, args, stats, excluded, depth):
    for read, mate in pairs:
        stats["bam_units"] += 1
        if read.is_unmapped:
            stats["unmapped"] += 1
            continue
        if read.is_qcfail:
            stats["qc_fail"] += 1
            continue
        if read.mapping_quality < args.min_mapq:
            stats["low_mapq"] += 1
            continue
        if read.reference_id in excluded:
            stats["excluded_contig"] += 1
            continue
        if args.mode in ("fragment", "umi"):
            key = fragment_key(read)
            if key is None:
                stats["invalid_fragment"] += 1
                continue
        else:
            key = ""
        if args.tags:
            try:
                values = [str(read.get_tag(t)) for t in args.tags]
            except KeyError:
                stats["missing_tag"] += 1
                continue
            if any(x in ("", "*", "-", "NA") for x in values):
                stats["empty_tag"] += 1
                continue
            if args.mode == "scrna":
                if ";" in values[2] or "," in values[2]:
                    stats["ambiguous_gene"] += 1
                    continue
                if read.has_tag("xf"):
                    stats["with_xf"] += 1
                    xf = int(read.get_tag("xf"))
                    # Bit 8 marks just one representative. Keep the other copies too.
                    if not (xf & 1) or xf & (2 | 4 | 32):
                        stats["excluded_xf"] += 1
                        continue
            key = "\t".join([key, *values])
        if read.is_duplicate:
            stats["kept_duplicate_flag"] += 1
        tid, blocks = -1, ()
        if depth and read.reference_id in depth.groups:
            tid = read.reference_id
            blocks = read.get_blocks()
            if mate is not None and not mate.is_qcfail and mate.mapping_quality >= args.min_mapq:
                blocks.extend(mate.get_blocks())
        yield key, tid, blocks


def write_buckets(records, buckets, tmp, depth):
    """Route whole families in one process so hash seeds cannot split a molecule."""
    paths = [tmp / str(i) for i in range(buckets)]
    sizes = [0] * buckets
    with ExitStack() as stack:
        files = [stack.enter_context(p.open("wb")) for p in paths]
        for record in records:
            key, tid, _ = record
            if depth and tid in depth.umi_mt_ids:
                # The coordinate-only comparator must see all UMIs at this position.
                key = key.partition("\t")[0]
            i = hash(key) % buckets
            marshal.dump(record, files[i])
            sizes[i] += 1
    return [(path, size) for path, size in zip(paths, sizes) if size]


def count_records(records, depth, hist):
    if depth and depth.groups:
        depth.count_bucket(records, hist)
    else:
        hist.update(Counter(key for key, _, _ in records).values())


def count_batch(batch, depth):
    """Read one bucket at a time and return its batch's combined counts."""
    hist = Counter()
    for path, size in batch:
        with path.open("rb") as stream:
            count_records((marshal.load(stream) for _ in range(size)), depth, hist)
        path.unlink()
    return hist, depth.totals() if depth else None


def count_buckets(jobs, depth, workers):
    if workers <= 1:
        return count_batch(jobs, depth)[0]

    from concurrent.futures import ProcessPoolExecutor
    from concurrent.futures.process import BrokenProcessPool

    # Allocate large buckets first. Send the region definitions only once per batch.
    batches = [[] for _ in range(workers)]
    loads = [0] * workers
    for path, size in sorted(jobs, key=lambda job: job[1], reverse=True):
        i = min(range(workers), key=loads.__getitem__)
        batches[i].append((path, size))
        loads[i] += size
    try:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            # Keep the parent depth counters empty until all batches have been sent.
            results = list(pool.map(count_batch, batches, repeat(depth)))
    except BrokenProcessPool as exc:
        raise ValueError("A bucket worker exited unexpectedly. Check available memory, "
                         "reduce --threads or increase --buckets.") from exc

    hist = Counter()
    for counts, totals in results:
        hist.update(counts)
        if depth:
            depth.merge_totals(totals)
    return hist


def read_histogram(path):
    hist = Counter()
    with path.open(encoding="utf-8") as stream:
        for i, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            try:
                k, count = map(int, line.split())
                if k <= 0 or count < 0:
                    raise ValueError
            except ValueError as exc:
                raise ValueError(f"Histogram line {i} requires two integers: a positive copy count "
                                 "and a nonnegative molecule count.") from exc
            if count:
                hist[k] += count
    return hist


def histogram_unit(path, sample):
    """Use the companion summary only if its counts match the input histogram."""
    if not path.name.endswith(".hist.tsv"):
        return None
    summary = path.with_suffix("").with_suffix(".summary.tsv")
    try:
        with summary.open(encoding="utf-8-sig", newline="") as stream:
            row = next(csv.DictReader(stream, delimiter="\t"), {})
    except (OSError, UnicodeError, csv.Error):
        return None
    counts = {"eligible_now": sample.eligible, "distinct_now": sample.distinct, "singletons": sample.singletons}
    if row.get("unit") in ("reads", "read pairs") and all(row.get(k) == str(v) for k, v in counts.items()):
        return row["unit"]
    return None


class Sample:
    def __init__(self, hist, raw, eligible, distinct, depth=None):
        self.hist = hist
        self.raw = raw
        self.eligible = eligible
        self.distinct = distinct
        self.depth = depth

    @property
    def saturation(self):
        return 1 - self.distinct / self.eligible

    @property
    def singletons(self):
        return self.hist[1]


def load_sample(args, stats, notes):
    depth = None
    if args.mode == "hist":
        freq = read_histogram(args.input)
    else:
        chunk_size = 200_000_000 if args.no_depth else 40_000_000
        # More, smaller buckets limit the memory held by concurrent workers.
        bucket_count = args.buckets or min(256, args.threads * (1 + args.input.stat().st_size // chunk_size))
        stats["buckets"] = bucket_count
        freq, depth = scan_bam(args, stats, bucket_count)
        if stats["unmatched_ends"]:
            notes.append(f"{stats['unmatched_ends']:,} reads had no matching mate. "
                         "Only the selected mate contributes to depth for incomplete pairs.")
        if stats["unpaired"] and (stats["read1"] or stats["read2"]):
            raise ValueError("The BAM contains both single-end and paired-end primary records. Analyze them separately.")
        if stats["read1"] != stats["read2"]:
            notes.append(f"R1 and R2 counts differ. R{args.mate} determines the pair count. "
                         "Check the selected mate and the original number of pairs.")
        if args.mode == "fragment":
            notes.append("Fragment coordinates serve as molecule identifiers. Saturation may be overestimated "
                         "for amplicons or highly expressed transcripts.")
        if args.mode == "scrna":
            notes.append("Single-cell counts use the cell barcode, UMI and a single gene ID. "
                         "The xf filter applies when available. Counts may differ from Cell Ranger summaries.")
        if stats["missing_tag"]:
            notes.append(f"Excluded {stats['missing_tag']:,} records with missing tags. Check --tags and --mate.")
    eligible = sum(k * v for k, v in freq.items())
    if not eligible:
        raise ValueError(f"No records passed filtering. Check the mode, tags, mate and filters. Counts: {dict(stats)}")
    observed = stats.get("bam_units", eligible)
    if args.raw_reads is not None and args.raw_reads < observed:
        raise ValueError(f"--raw-reads must be at least the observed count of {observed:,} reads or read pairs.")
    if args.raw_reads is None:
        if args.mode == "hist":
            notes.append("No raw count was supplied. The estimate assumes that all reads or pairs passed filtering.")
        else:
            notes.append("The raw count comes from primary BAM records. For a filtered BAM, supply the original "
                         "count with --raw-reads.")
    sample = Sample(freq, args.raw_reads or observed, eligible, sum(freq.values()), depth)
    if sample.singletons == sample.eligible:
        notes.append("No duplicates were observed, so library saturation cannot be extrapolated. "
                     "Check the molecule definition and confirm the BAM retains duplicates.")
    elif not sample.singletons:
        notes.append("No molecules were observed exactly once. The yield of new molecules cannot be estimated reliably.")
    elif min(sample.singletons, sample.distinct - sample.singletons) < 100:
        notes.append("Fewer than 100 singletons or repeated molecules were observed. Sampling variation may be substantial.")
    return sample


# Size-biased Poisson mixture. A random eligible read sees j OTHER copies
# of its molecule with probability (j+1)*f[j+1]/N. Given its rate lambda,
# j follows Poisson(lambda). Collapse the far tail into one probability bin.
BINS = 25
RATES = tuple(10 ** (-5 + j * ((math.log10(75) + 5) / 120)) for j in range(121))


def read_spectrum(sample, half=False):
    """Read-weighted frequency spectrum, optionally after 50% Bernoulli thinning."""
    obs = [0.0] * (BINS + 1)
    # Stable summation order regardless of BAM order or hash partitioning.
    for k, count in sorted(sample.hist.items()):
        mass = k * count / sample.eligible
        if not half:
            obs[min(k - 1, BINS)] += mass
        elif k <= 256:  # For k > 256, P[Bin(k-1, .5) < 25] is negligible.
            prob = math.ldexp(mass, 1 - k)
            for j in range(min(k, BINS)):
                obs[j] += prob
                prob *= (k - 1 - j) / (j + 1)
    obs[-1] = max(0.0, 1.0 - math.fsum(obs[:-1]))
    return tuple(obs)


def poisson_column(rate):
    probabilities = [math.exp(-rate)]
    for j in range(1, BINS):
        probabilities.append(probabilities[-1] * rate / j)
    probabilities.append(max(0.0, 1.0 - math.fsum(probabilities)))
    return tuple(probabilities)


POISSON_GRID = tuple(poisson_column(rate) for rate in RATES)


@lru_cache(maxsize=16)
def mixture_fit(obs):
    """Maximum-likelihood grid fit by EM. Return weights for predicting discoveries."""
    # Bins with zero observations contribute zero to every update.
    active = [j for j, mass in enumerate(obs) if mass > 0]
    masses = [obs[j] for j in active]
    columns = [tuple(col[j] for j in active) for col in POISSON_GRID]
    rows = list(zip(*columns))
    weights = [1.0 / len(RATES)] * len(RATES)
    for _ in range(3000):
        ratios = [mass / max(sumprod(row, weights), 1e-100) for mass, row in zip(masses, rows)]
        update = [w * sumprod(col, ratios) for w, col in zip(weights, columns)]
        if sum(abs(a - b) for a, b in zip(update, weights)) < 1e-9:
            break
        weights = update
    unseen = [w * col[0] for w, col in zip(weights, POISSON_GRID)]
    total = math.fsum(unseen)
    # Anchor the initial discovery probability at Good-Turing f1/N.
    return tuple(w / total for w in unseen), total


def discovery_factor(weights, extra_fold):
    return math.fsum(w * (-math.expm1(-extra_fold * rate) / rate)
                     for w, rate in zip(weights, RATES))


def mixture_model(sample, stats, notes):
    weights, fitted = mixture_fit(read_spectrum(sample))
    observed = sample.singletons / sample.eligible
    stats["fit_singleton_rate"] = fitted
    if abs(fitted - observed) > max(0.005, observed * 0.1):
        notes.append("The fitted singleton fraction differs substantially from the observed fraction. "
                     "Check the distribution of copy counts.")

    def gain(fold):
        return sample.singletons * discovery_factor(weights, fold - 1)

    # Internal diagnostic only. The thinned and original data are not independent.
    half = read_spectrum(sample, half=True)
    half_weights, _ = mixture_fit(half)
    predicted = sample.eligible * 0.5 * half[0] * discovery_factor(half_weights, 1)
    actual = math.fsum(v * math.ldexp(1.0, -min(k, 1075)) for k, v in sample.hist.items())
    error = predicted / actual - 1
    stats["half_depth_gain_relative_error"] = error
    if abs(error) > 0.10:
        notes.append(f"The half-depth check estimated the gain in molecules with a relative error of {error:+.1%}. "
                     "The absolute error exceeds 10%. Interpret the forecast with caution.")
    return gain


def preseq_model(sample, hist_path, max_fold, terms=None):
    """Use preseq's point estimate beyond the observed depth, preserving the observed start."""
    n = sample.eligible
    # Keep long automatic forecasts bounded in size without changing the fixed-limit grid.
    step = max(1, n // 100, math.ceil(n * max_fold / 20000))
    limit = math.ceil(n * max_fold) + 2 * step
    command = ["preseq", "lc_extrap", "-H", "-Q", "-s", str(step), "-e", str(limit)]
    if terms is not None:
        command.extend(["-x", str(terms)])
    command.append(str(hist_path.resolve()))
    run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if run.returncode:
        raise ValueError(f"preseq extrapolation failed. {run.stderr.strip()} "
                         "Try --model mixture.")
    x, y = [1.0], [0.0]
    for line in run.stdout.splitlines():
        fields = line.split()
        if not fields or fields[0] == "TOTAL_READS":
            continue
        depth, unique = map(float, fields[:2])
        if depth <= n:
            continue
        fold, gained = depth / n, unique - sample.distinct
        if (not math.isfinite(gained) or fold <= x[-1] or gained < y[-1] - 0.11
                or gained - y[-1] > (fold - x[-1]) * n + 0.11
                or unique / fold > (sample.distinct + y[-1]) / x[-1] + 0.11):
            raise ValueError("The preseq curve fails consistency checks for distinct molecules and saturation. "
                             "Check the histogram.")
        x.append(fold)
        y.append(max(y[-1], gained))
    if x[-1] < max_fold:
        raise ValueError("The preseq output does not cover the requested sequencing range.")

    def interpolate(fold):
        i = bisect_right(x, fold)
        if i == 0:
            return y[0]
        if i == len(x):
            return y[-1]
        fraction = (fold - x[i - 1]) / (x[i] - x[i - 1])
        return y[i - 1] + fraction * (y[i] - y[i - 1])

    return interpolate


def mt_scenario(hist, fraction):
    """Expected copy counts if each of k-1 within-family boundaries splits with probability p.

    A run of j copies may be the whole family, an end run, or an interior
    run. Only k <= 256 needs separate bins in read_spectrum. Keep exact
    totals (including the tail) separately when constructing the Sample.
    """
    p = fraction
    remaining = sum(hist.values())
    bases = sum(k * v for k, v in hist.items())
    bins = Counter()
    for j in range(1, min(256, max(hist, default=0)) + 1):
        remaining -= hist[j]
        bases -= j * hist[j]
        end_runs = 2 * p * remaining
        interior_runs = p ** 2 * (bases - (j + 1) * remaining)
        bins[j] = (1 - p) ** (j - 1) * (hist[j] + end_runs + interior_runs)
    return bins


def automatic_fold(raw, rows):
    """Round up strictly, using integer counts so an exact 5x target gets a 10x range."""
    required = max((r["total_raw"] or raw for r in rows), default=raw)
    return (required // (AUTO_FOLD_STEP * raw) + 1) * AUTO_FOLD_STEP


def target_volume(raw, limit, target, current, predict):
    """Find the first integer sequencing volume meeting a saturation or depth target."""
    if target is None:
        return "observed", None
    if current is None:
        return "no_coverage", None
    if current >= target or math.isclose(current, target, rel_tol=1e-14):
        return "already_reached", raw
    if predict is None:
        return "insufficient_data", None
    lo, hi = raw, limit or AUTO_FOLD_STEP * raw
    value = predict(hi)
    while value < target:
        if limit:
            return "beyond_limit", None
        lo, hi = hi, 2 * hi
        previous, value = value, predict(hi)
        if value <= previous:
            return "beyond_limit", None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if predict(mid) >= target:
            hi = mid
        else:
            lo = mid
    return "estimated", hi


def depth_estimate(args, sample, target, goal, rescue, notes):
    """Apply a local saturation model to the sum of unique molecule-base observations."""
    hist = target.hist
    bp = sum(k * v for k, v in hist.items())
    unique = sum(hist.values())
    length = target.length
    added = (bp - unique) * rescue
    adjusted = unique + added
    current = adjusted / length
    spectrum = mt_scenario(hist, rescue) if rescue else hist
    local = Sample(spectrum, sample.raw, bp, adjusted)
    gain = None
    diagnostics = {}
    name = depth_label(target.group, target.scope, rescue)
    if 0 < local.singletons < bp and unique < bp:
        warnings = []
        gain = mixture_model(local, diagnostics, warnings)
        if goal:
            notes.extend(f"[{name}] {message}" for message in warnings)

    def predict(raw):
        if raw == sample.raw:
            return current
        if gain is None:
            return None
        return (adjusted + gain(raw / sample.raw)) / length

    limit = math.floor(sample.raw * args.max_fold)
    if not limit and gain and goal and current < goal and goal >= predict(math.inf):
        # The mixture approaches a finite depth even with unlimited sequencing.
        status, total = "beyond_limit", None
    else:
        status, total = target_volume(sample.raw, limit, goal, current if bp else None, predict if gain else None)
    if not limit and status == "beyond_limit":
        notes.append(f"The model for {name} cannot reach the requested depth. "
                     "This target was excluded from automatic range selection.")
    extra = total - sample.raw if total is not None else None
    if goal and 0 < target.molecules < 100 and not rescue:
        notes.append(f"Only {target.molecules:,} distinct molecules were found for {name}. "
                     "Regional estimates may be unstable.")
    if total and total > 3 * sample.raw:
        notes.append(f"The target for {name} requires more than three times the current sequencing volume. "
                     "Consider sequencing in stages and reassessing after each stage.")
    coord = target.coord_bases if sample.depth.umi_mt_ids and target.group == "mt" else None
    row = dict(group=target.group, scope=target.scope, references=sample.depth.describe(target),
               intervals=sum(map(len, target.regions.values())), mode=args.mode, max_fold=args.max_fold,
               region_bp=length, molecules=target.molecules, template_bp=bp, dedup_bp=unique,
               strict_depth=unique / length, coord_depth=coord / length if coord is not None else None,
               umi_recovered_fraction=ratio(unique - coord, bp - coord) if coord is not None else None,
               rescue_fraction=rescue, added_depth=added / length, effective_depth=current,
               local_saturation=1 - adjusted / bp if bp else None,
               target_depth=goal, status=status, raw_now=sample.raw, total_raw=total, extra_raw=extra,
               depth_at_double=predict(2 * sample.raw) if not limit or args.max_fold >= 2 else None,
               expected_depth=predict(total) if total else None, depth_at_limit=None,
               half_depth_gain_relative_error=diagnostics.get("half_depth_gain_relative_error"))
    return row, predict if gain else None


def depth_label(group, scope, rescue):
    name = GROUPS[group] + (" (selected regions)" if scope == "selected" else " (full length)")
    return name + (f", {rescue*100:g}% rescue" if rescue else "")


def depth_results(args, sample, notes):
    if sample.depth is None:
        return [], []
    if args.mode == "scrna":
        notes.append("In RNA libraries, depth measures transcript coverage of the reference. "
                     "It cannot be used to infer genomic DNA depth.")
    rows, predictors = [], []
    for group, goal in [("autosome", args.autosome_depth), ("mt", args.mt_depth)]:
        scopes = sample.depth.bins.get(group)
        if not scopes:
            notes.append(f"Skipped depth analysis for {GROUPS[group]} because no matching contigs were included.")
            continue
        if group == "mt" and args.mode == "fragment":
            notes.append("Coordinate deduplication can merge independent mitochondrial molecules. "
                         "Use --mode umi when corrected molecular tags are available.")
        for scope in scopes:
            target = goal if scope is scopes[-1] else None
            for fraction in [0.0] + (args.mt_rescue if group == "mt" else []):
                row, predict = depth_estimate(args, sample, scope, target, fraction, notes)
                rows.append(row)
                predictors.append(predict)
    if args.mt_rescue:
        notes.append("Mitochondrial rescue scenarios show sensitivity to the assumed fraction of removed "
                     "coverage that came from independent molecules. The user supplies this fraction.")
    if args.autosome_depth and args.mt_depth:
        auto = next(r for r in rows if r["group"] == "autosome" and r["target_depth"])
        for row in rows:
            if row["group"] == "mt" and row["target_depth"]:
                amounts = auto["extra_raw"], row["extra_raw"]
                row["both_extra_raw"] = max(amounts) if None not in amounts else None
    return rows, predictors


def ratio(numerator, denominator):
    return numerator / denominator if denominator > 0 else None


class Forecast:
    def __init__(self, sample, gain, limit):
        self.sample = sample
        self.gain = gain
        self.limit = limit

    def point(self, raw):
        s = self.sample
        fold = raw / s.raw
        extra = raw - s.raw
        eligible = fold * s.eligible
        gained = self.gain(fold) if extra else 0.0
        distinct = s.distinct + gained
        if not extra:
            marginal = ratio(s.raw, s.singletons)
        else:
            # Local cost over a small interval ending at this depth (at most 1% of R).
            step = min(fold - 1, 0.01)
            marginal = ratio(step * s.raw, gained - self.gain(max(1, fold - step)))
        return dict(total_raw=raw, fold=fold, eligible=eligible, distinct=distinct,
                    saturation=1 - distinct / eligible, extra_raw=extra,
                    extra_eligible=eligible - s.eligible, new_distinct=gained,
                    avg_raw_per_new=ratio(extra, gained), marginal_raw_per_new=marginal)

    def saturation_at(self, raw):
        s = self.sample
        fold = raw / s.raw
        return 1 - (s.distinct + self.gain(fold)) / (fold * s.eligible)

    def solve(self, target):
        """Only compute marginal yield once the target volume is known."""
        s = self.sample
        status, total = target_volume(s.raw, self.limit, target, s.saturation, self.saturation_at if self.gain else None)
        return status, self.point(total) if total is not None else {}

    def curve(self, targets):
        """Observed, thinned and extrapolated points, including exact target depths."""
        s = self.sample
        rows = []
        for raw in sorted({round(s.raw * i / 20) for i in range(1, 20)} - {0, s.raw}):
            fold = raw / s.raw
            distinct = math.fsum(v * (1 - (1 - fold) ** k) for k, v in s.hist.items())
            slope = math.fsum(k * v * (1 - fold) ** (k - 1) for k, v in s.hist.items())
            rows.append(dict(source="thinned", total_raw=raw, fold=fold, eligible=fold * s.eligible,
                             distinct=distinct, saturation=1 - distinct / (fold * s.eligible),
                             marginal_raw_per_new=ratio(s.raw, slope)))
        rows.append(dict(source="observed", **self.point(s.raw)))
        if self.gain is None:
            return rows
        depths = {s.raw + round((self.limit - s.raw) * i / 100) for i in range(1, 100)}
        depths.add(self.limit)
        depths.update(round(s.raw * x) for x in VOLUME_FOLDS)
        depths.update(p["total_raw"] for p in targets if p.get("total_raw"))
        for raw in sorted(depths):
            if s.raw < raw <= self.limit:
                rows.append(dict(source="predicted", **self.point(raw)))
        return rows


LABELS = {"already_reached": "Reached", "estimated": "Estimated",
          "observed": "Observed", "no_coverage": "No coverage",
          "insufficient_data": "Insufficient"}


def status_label(row):
    if row["status"] == "beyond_limit":
        return f"Over {row['max_fold']:g}×"
    return LABELS[row["status"]]


def joint_depth_text(row, depths):
    if row["both_extra_raw"] is not None:
        return number(row["both_extra_raw"])
    for target in depths:
        if (target is row or target["group"] == "autosome") and target["status"] == "beyond_limit":
            return status_label(target)
    return "Unavailable"


def number(value, decimals=0):
    return "—" if value is None else f"{value:,.{decimals}f}"


def percent(value):
    return "—" if value is None else f"{value:.2%}"


def relative_volume(fold):
    return "—" if fold is None else f"{fold:.2f}×"


def write_table(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def depth_text(value):
    if value is None:
        return "—"
    return (f"{value:,.3f}" if value >= 0.01 else f"{value:.4g}") + "×"


def unit_titles(unit):
    passing = {"reads": "read", "read pairs": "pair"}.get(unit, "observation")
    return f"{unit.capitalize()} per passing {passing}", f"{unit.capitalize()} per new molecule"


def terminal(sample, results, curve, unit, notes, depths):
    passing_title, cost_title = unit_titles(unit)
    print(f"Raw {unit}  {sample.raw:,}   Passed filters  {sample.eligible:,}   Distinct molecules  {sample.distinct:,}")
    print(f"Pass rate  {sample.eligible / sample.raw:.2%}   {passing_title}  {sample.raw / sample.eligible:.2f}")
    print(f"Current saturation  {sample.saturation:.2%}   {cost_title}  "
          f"{number(ratio(sample.raw, sample.singletons), 2)}")
    if depths:
        print("\nMean depth after deduplication (including positions with zero coverage)")
    for r in depths:
        label = depth_label(r["group"], r["scope"], r["rescue_fraction"])
        if r["scope"] == "selected":
            label += " (" + r["references"] + ")"
        print(f"  {label}   {r['region_bp']:,} bp   {depth_text(r['effective_depth'])}")
        if r["coord_depth"] is not None:
            print(f"    Coordinate-only depth  {depth_text(r['coord_depth'])}   "
                  f"Fraction recovered with UMIs  {percent(r['umi_recovered_fraction'])}")
        if r["target_depth"]:
            print(f"    Target  {depth_text(r['target_depth'])}   {status_label(r)}", end="")
            if r["extra_raw"] is not None:
                print(f"   Additional {unit}  {r['extra_raw']:,}   Total {unit}  {r['total_raw']:,}", end="")
            elif r["status"] == "beyond_limit":
                print(f"   Depth at forecast limit  {depth_text(r['depth_at_limit'])}", end="")
            print()
        if "both_extra_raw" in r:
            print(f"    Additional {unit} for both depth targets  {joint_depth_text(r, depths)}")
    for row in results:
        status = row["status"]
        print(f"\nTarget saturation  {row['target']:.2%}   {status_label(row)}")
        if status == "beyond_limit":
            last = curve[-1]
            print(f"  Forecast limit  {last['fold']:.2f}x   Expected saturation  {last['saturation']:.2%}")
        if row["extra_raw"] is None:
            continue
        print(f"  Additional {unit}  {row['extra_raw']:,}   Total {unit}  {row['total_raw']:,}"
              f"   Expected new molecules  {row['new_distinct']:,.1f}")
        if status == "estimated":
            print(f"  {cost_title}  {number(row['marginal_raw_per_new'], 2)}")
    for note in notes:
        print(f"Note  {note}")


def chart(rows, key, title, targets):
    """Inline SVG. The report works offline, including tooltips on forecast points."""
    data = [row for row in rows if row.get(key) is not None]
    if len(data) < 2:
        return ""
    xmax = rows[-1]["fold"]
    ymax = 1 if key == "saturation" else max(r[key] for r in data) * 1.08

    def x(fold):
        return 62 + 478 * fold / xmax

    def y(value):
        return 226 - 196 * value / ymax

    def fmt(value):
        return percent(value) if key == "saturation" else number(value, 2)

    svg = [f'<figure><h3>{title}</h3><svg viewBox="0 0 570 269" role="img" aria-label="{title}">']
    for i in range(5):
        tick = ymax * i / 4
        label = f"{tick:.0%}" if key == "saturation" else f"{tick:.3g}"
        svg.append(f'<path d="M62 {y(tick)}H540" stroke="#e0e8ea"/>'
                   f'<text x="53" y="{y(tick)+4}" text-anchor="end">{label}</text>')
        tick = xmax * i / 4
        svg.append(f'<text x="{x(tick)}" y="247" text-anchor="middle">{tick:.3g}×</text>')
    if key == "saturation":
        for row in targets:
            level = y(row["target"])
            svg.append(f'<path d="M62 {level}H540" stroke="#c27b31" stroke-dasharray="5 4"/>')
    svg.append(f'<path d="M{x(1)} 24V226" stroke="#8394a4" stroke-dasharray="3 3"/>')
    for forecast, color in [(False, "#007d73"), (True, "#315bc3")]:
        points = " ".join(f'{x(r["fold"]):.2f},{y(r[key]):.2f}' for r in data
                          if r["source"] == "observed" or (r["source"] == "predicted") == forecast)
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.8" points="{points}"/>')
    target_depths = {r.get("total_raw") for r in targets}
    for r in data:
        color = "#007d73" if r["source"] == "observed" else (
            "#c27b31" if r["total_raw"] in target_depths else "transparent")
        tip = f'{r["fold"]:.3f}× · Total {r["total_raw"]:,} · {fmt(r[key])}'
        svg.append(f'<circle cx="{x(r["fold"]):.2f}" cy="{y(r[key]):.2f}" r="4.5" '
                   f'fill="{color}"><title>{tip}</title></circle>')
    return "".join(svg) + "</svg></figure>"


def table(labels, rows, wrapper_class="scroll"):
    header = "".join(f"<th>{html.escape(col)}</th>" for col in labels)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(str(x))}</td>" for x in row)
                   + "</tr>" for row in rows)
    return f'<div class="{wrapper_class}"><table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div>'


def depth_report(rows, args):
    if not rows:
        return ""
    unit = rows[0]["unit"]
    display = []
    extra = []
    selections = []
    for r in rows:
        name = depth_label(r["group"], r["scope"], r["rescue_fraction"])
        if r["scope"] == "selected" and not r["rescue_fraction"]:
            group = "autosomes" if r["group"] == "autosome" else "mitochondrial DNA"
            selections.append(f"Selected regions for {group} include {html.escape(r['references'])}")
        display.append([name, number(r["region_bp"]), depth_text(r["effective_depth"]),
                        depth_text(r["target_depth"]), status_label(r), number(r["extra_raw"]),
                        number(r["total_raw"]), depth_text(r["depth_at_limit"])])
        if r["coord_depth"] is not None:
            effect = (f"UMIs recovered {percent(r['umi_recovered_fraction'])} of the coverage removed by coordinates alone."
                      if r["umi_recovered_fraction"] is not None else "No coordinate duplicates were observed.")
            extra.append(f"Coordinate-only depth for {name} was {depth_text(r['coord_depth'])}. {effect}")
        if "both_extra_raw" in r:
            amount = r["both_extra_raw"]
            scenario = (f"{r['rescue_fraction']*100:g}% mitochondrial rescue"
                        if r["rescue_fraction"] else "strict deduplication")
            if amount is None:
                extra.append(f"Both depth targets under {scenario} · {joint_depth_text(r, rows)}")
            else:
                extra.append(f"Reaching both depth targets under {scenario} requires "
                             f"{amount:,} additional {unit}.")
    body = table(["Reference", "Length (bp)", "Mean depth", "Target depth", "Status", f"Additional {unit}",
                  f"Total {unit}", f"Depth at {args.max_fold:g}× volume"], display)
    selected = "<p>" + ". ".join(selections) + ".</p>" if selections else ""
    return ('<h2>Sequencing needed for target mean depth</h2>' + selected + body
            + '<p>Each molecule counts once per position. The mean includes positions with zero coverage. '
              'Each region group uses its own copy counts. To meet both depth targets, use the larger estimate. '
              'The library saturation target is calculated separately.</p>'
            + "".join(f"<p><strong>{item}</strong></p>" for item in extra))


def yield_cells(row):
    return [number(row["new_distinct"], 1), number(row["marginal_raw_per_new"], 2)]


def report(args, sample, results, curve, unit, notes, stats, depths):
    passing_title, cost_title = unit_titles(unit)
    yield_titles = ["Expected new molecules", cost_title]
    overview = table(
        [f"Raw {unit}", "Passed filters", "Pass rate", passing_title,
         "Distinct molecules", "Saturation", cost_title],
        [[number(sample.raw), number(sample.eligible), percent(sample.eligible / sample.raw),
          number(sample.raw / sample.eligible, 2), number(sample.distinct), percent(sample.saturation),
          number(ratio(sample.raw, sample.singletons), 2)]])
    plan = table(
        ["Target", "Status", "Relative", f"Additional {unit}", f"Total {unit}", *yield_titles],
        [[percent(r["target"]), status_label(r), relative_volume(r["fold"]), number(r["extra_raw"]),
          number(r["total_raw"]), *yield_cells(r)] for r in results],
        wrapper_class="scroll plan")
    figures = (chart(curve, "saturation", "Library saturation", results)
               + chart(curve, "marginal_raw_per_new", cost_title, results))
    budget_sizes = {round(sample.raw * x) for x in VOLUME_FOLDS}
    budget_sizes.add(curve[-1]["total_raw"])
    budgets = table(
        ["Relative", f"Additional {unit}", "Expected saturation", *yield_titles],
        [[relative_volume(r["fold"]), number(r["extra_raw"]), percent(r["saturation"]), *yield_cells(r)]
         for r in curve if r["total_raw"] in budget_sizes and r["source"] != "thinned"])
    tips = "".join(f"<li>{html.escape(n)}</li>" for n in notes)
    settings = dict(mode=args.mode, tags=",".join(args.tags), model=args.model, unit=unit,
                    preseq_terms=args.preseq_terms, max_fold=args.max_fold, mate=args.mate,
                    min_mapq=args.min_mapq, exclude_contig=",".join(args.exclude_contig),
                    library=args.library, raw_reads=args.raw_reads, region=" ".join(args.region),
                    bed=args.bed, autosomes=args.autosomes,
                    mt_contigs=args.mt_contigs, depth_model="mixture" if depths else None)
    settings.update(stats)
    settings["Command"] = args.command
    detail = table(["Parameter or count", "Value"], ((k, v) for k, v in settings.items() if v not in (None, "")))
    name = html.escape(args.input.name)
    return """<!DOCTYPE html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<style>
body{font:15px/1.65 system-ui,sans-serif;max-width:1190px;margin:2rem auto;
padding:0 3%;color:#163246;background:#fafcfd}h1,h2,h3{line-height:1.3}h1{font-size:26px;margin:0 0 16px}
h2{font-size:19px;margin:28px 0 12px}h3{font-size:16px;margin:0 0 8px}
p,li{color:#496473}table{width:100%;border-collapse:collapse;background:white}
td,th{text-align:right;white-space:nowrap;padding:10px 12px;font-variant-numeric:tabular-nums}
th{background:#e7f3f1;color:#145c57;font-size:14px;white-space:normal;text-wrap:balance;line-height:1.35;vertical-align:bottom}
td{border-bottom:1px solid #e0e8ea}
td:first-child,th:first-child{text-align:left}tr:hover{background:#f0f6ff}
.scroll:not(.plan) td:nth-child(3),.plan td:nth-child(4){font-weight:650}
details th:first-child{min-width:min(40vw,14rem)}details td{white-space:normal;overflow-wrap:anywhere}
details tbody tr:last-child td:last-child{font:13px/1.6 Consolas,monospace;white-space:pre-wrap}
.scroll{overflow:auto}figure{margin:0;background:white;padding:16px}svg{width:100%}
text{font:12px system-ui;fill:#496473}circle:hover{fill:#d0862e}.charts{display:grid;gap:12px;
grid-template-columns:repeat(auto-fit,minmax(min(410px,100%),1fr))}summary{cursor:pointer}
</style>""" + f"""
<title>calcSat · {name}</title><main><h1>Library saturation and resequencing estimates</h1>
{overview}{depth_report(depths, args)}<h2>Sequencing needed for target saturation</h2>{plan}
<p>Relative shows the total sequencing volume as a multiple of the current volume (1.00×). The last column estimates how many {unit} it takes to find one more distinct molecule as saturation approaches the target.</p>
<div class="charts">{figures}</div>
<p>The horizontal axis shows total sequencing volume relative to the current volume. Green shows subsampling, the green dot marks the observed value, and blue shows the forecast. Dashed orange lines mark saturation targets. Hover over a point to see its value.</p>
<h2>Expected yield at different sequencing volumes</h2>{budgets}
<h2>Interpreting the results</h2><ul><li>Saturation is one minus the ratio of distinct molecules to observations that passed filtering. At 80% saturation, about 80% of passing observations are repeats.</li>
<li>Estimates assume that sequencing continues on the same library with stable molecule abundances and filter pass rates. These are point estimates. Uncertainty increases with the extrapolation distance.</li>{tips}</ul>
<details><summary>Analysis settings and filter counts</summary>{detail}</details></main></html>"""


def run(args):
    args.out.parent.mkdir(parents=True, exist_ok=True)
    suffixes = ("summary.tsv", "curve.tsv", "html", "hist.tsv", "depth.tsv")
    outputs = {suffix: Path(f"{args.out}.{suffix}") for suffix in suffixes}
    if args.mode == "hist" and outputs["hist.tsv"].resolve() == args.input.resolve():
        # Reuse the original histogram, including any comments and formatting.
        del outputs["hist.tsv"]
    inputs = {p.resolve() for p in (args.input, args.bed) if p}
    if any(p.resolve() in inputs for p in outputs.values()):
        raise ValueError("An output path matches an input file. Choose a different prefix with -o.")

    # Stage files beside the destination so each replacement is atomic.
    with tempfile.TemporaryDirectory(dir=str(args.out.parent), prefix=".calcSat-") as tmp:
        staged = {suffix: Path(tmp) / suffix for suffix in suffixes}
        try:
            results = analyze(args, staged)
        except ValueError:
            # Keep a new histogram for retrying a failed preseq fit without replacing prior results.
            hist = outputs.get("hist.tsv")
            if args.model == "preseq" and hist and not hist.exists() and staged["hist.tsv"].is_file():
                staged["hist.tsv"].replace(hist)
            raise
        for suffix, path in outputs.items():
            if staged[suffix].is_file():
                staged[suffix].replace(path)
                if suffix == "depth.tsv" and not args.quiet:
                    print(f"Depth table  {path}")
    if not args.quiet:
        print(f"Report  {outputs['html']}")
    return results


def saturation_results(args, forecast, unit, stats, depths):
    """Keep the same summary columns for reached, estimated and unavailable targets."""
    s = forecast.sample
    observed = dict(input=args.input.name, mode=args.mode, tags=",".join(args.tags),
                    model=args.model, preseq_terms=args.preseq_terms, unit=unit,
                    raw_now=s.raw, eligible_now=s.eligible, pass_rate=s.eligible / s.raw,
                    raw_per_eligible=s.raw / s.eligible, distinct_now=s.distinct,
                    singletons=s.singletons, saturation_now=s.saturation,
                    raw_per_new_now=ratio(s.raw, s.singletons), max_fold=args.max_fold,
                    half_depth_gain_relative_error=stats.get("half_depth_gain_relative_error"))
    for r in depths:
        if not r["rescue_fraction"]:
            label = r["group"] + ("_selected" if r["scope"] == "selected" else "")
            observed[label + "_mean_depth"] = r["strict_depth"]
            if r["target_depth"]:
                observed[label + "_target_depth"] = r["target_depth"]
                observed[label + "_depth_extra_raw"] = r["extra_raw"]
    blank = dict.fromkeys(forecast.point(s.raw))
    results = []
    for target in args.target:
        status, point = forecast.solve(target)
        results.append(dict(target=target, status=status, **observed, **(point or blank)))
    return results


def library_forecast(args, sample, hist_path, depths, stats, notes):
    limit = math.floor(sample.raw * args.max_fold)
    if not 0 < sample.singletons < sample.eligible:
        return Forecast(sample, None, limit)
    if args.model == "mixture":
        return Forecast(sample, mixture_model(sample, stats, notes), limit)

    # preseq needs a finite endpoint up front. Ensure the curve extends past the
    # target, including when it is reached exactly at a multiple of five.
    fold = args.max_fold or automatic_fold(sample.raw, depths)
    target = max(args.target)
    previous = None
    while True:
        gain = preseq_model(sample, hist_path, fold, args.preseq_terms)
        forecast = Forecast(sample, gain, math.floor(sample.raw * fold))
        if args.max_fold:
            return forecast
        saturation = forecast.saturation_at(forecast.limit - 1)
        if saturation >= target:
            return forecast
        if previous is not None and saturation <= previous:
            notes.append("The preseq saturation curve stopped increasing before the highest target was reached.")
            return forecast
        previous = saturation
        fold *= 2


def analyze(args, paths):
    stats, notes = Counter(), []
    s = load_sample(args, stats, notes)
    if args.mode == "hist":
        unit = histogram_unit(args.input, s) or "reads or read pairs"
    else:
        unit = "read pairs" if stats["read1"] or stats["read2"] else "reads"

    depths, predictors = depth_results(args, s, notes)
    with paths["hist.tsv"].open("w", encoding="utf-8") as stream:
        for k, count in sorted(s.hist.items()):
            stream.write(f"{k}\t{count}\n")

    forecast = library_forecast(args, s, paths["hist.tsv"], depths, stats, notes)
    results = saturation_results(args, forecast, unit, stats, depths)

    # Resolve one range for all tables and charts without refitting any depth model.
    if not args.max_fold:
        rows = results + depths
        args = argparse.Namespace(**vars(args))
        args.max_fold = automatic_fold(s.raw, rows)
        forecast.limit = s.raw * args.max_fold
        for row in rows:
            row["max_fold"] = args.max_fold
        if not args.quiet:
            print(f"Automatic forecast limit  {args.max_fold:g}×")
    for row, predict in zip(depths, predictors):
        row.update(input=args.input.name, unit=unit, depth_model="mixture")
        if predict:
            row["depth_at_limit"] = predict(forecast.limit)
    if depths:
        write_table(paths["depth.tsv"], depths)
    curve = forecast.curve(results)

    if unit == "reads or read pairs":
        notes.append("The histogram uses the original counting unit, either single reads or read pairs.")
    if args.mode == "scrna" and unit == "reads":
        notes.append("If the BAM retains only one cDNA record per pair, each reported read represents one original pair.")
    if s.eligible < 0.5 * s.raw:
        notes.append("Fewer than 50% of observations passed filtering. Check the library mode and filters. "
                     "The estimated raw sequencing volume is sensitive to the pass rate.")
    if any(r["status"] == "beyond_limit" for r in results):
        notes.append(f"Expected saturation at {curve[-1]['fold']:.2f}x the current volume is "
                     f"{curve[-1]['saturation']:.2%}. At least one target exceeds the forecast range.")
    if any((r["fold"] or 0) > 3 for r in results):
        notes.append("At least one target requires more than three times the current sequencing volume. "
                     "Consider sequencing in stages and reassessing after each stage.")
    for result in results:
        result["saturation_at_limit"] = curve[-1]["saturation"] if forecast.gain else None

    write_table(paths["summary.tsv"], results)
    write_table(paths["curve.tsv"], curve)
    paths["html"].write_text(report(args, s, results, curve, unit, notes, stats, depths), encoding="utf-8")
    if not args.quiet:
        terminal(s, results, curve, unit, notes, depths)
    return results


def main():
    try:
        run(arguments())
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
