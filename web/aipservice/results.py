"""Parse the offset pipeline's result tables into the JSON the report page charts.

The pipeline (``aip.asite_algorithm_improved_second_offset_correction``) writes two files:

``A-site_offsets.tab``
    Several titled tables, each one a title line, a header row starting with "F" and data rows
    up to the next blank line.

``Perc_of_genes_for_all_offsets.tab``
    For each fragment size: the size, then for each of the three frames that frame's
    percentage-of-genes per offset (0, 3, 6, ...), each frame closed by an extra tab.
"""
import os

FRAMES = 3
OFFSETS_FILE = "A-site_offsets.tab"
PERC_FILE = "Perc_of_genes_for_all_offsets.tab"

OFFSETS = "Most probable Offsets for Fragment Size and Frame (including coverage data)"
NUMBER_OF_GENES = "Number of genes"
NUMBER_OF_READS = "Number of reads"


def read_sections(lines, titles):
    """Return {title: [row, ...]} for the titled tables in ``lines``; header rows are dropped."""
    sections = {title: [] for title in titles}
    current = None
    for line in lines:
        line = line.strip()
        if current is None:
            if line in sections:
                current = line
        elif not line:
            current = None
        elif not line.startswith("F"):
            sections[current].append(line.split("\t"))
    return sections


def fragment_size_histogram(read_rows):
    """Per-frame bar traces: share of all reads (%) at each fragment size."""
    traces = [{"x": [], "y": [], "type": "bar", "name": f"Frame {frame}"} for frame in range(FRAMES)]
    for row in read_rows:
        for frame in range(FRAMES):
            traces[frame]["x"].append(row[0])
            traces[frame]["y"].append(int(row[frame + 1]))

    total = sum(sum(trace["y"]) for trace in traces)
    for trace in traces:
        trace["y"] = [reads / total * 100 if total else 0 for reads in trace["y"]]
    return traces


def parse_perc_line(line):
    """Split one row of the percentage file into (fragment size, [frame 0 values, frame 1 values, frame 2 values])."""
    fields = line.rstrip("\r\n").split("\t")
    frag, frames, current = fields[0], [], []
    for field in fields[1:]:
        if field == "":  # the extra tab that closes a frame
            frames.append(current)
            current = []
        else:
            current.append(field)
    if current:
        frames.append(current)
    frames += [[] for _ in range(FRAMES - len(frames))]
    return frag, frames[:FRAMES]


def offset_distribution(lines):
    """Per-frame bar traces, one per fragment size: percentage of genes at each offset."""
    traces = {frame: [] for frame in range(FRAMES)}
    seen_data = False
    for line in lines:
        if not line.strip():
            continue
        if line[0] in "PF":
            if seen_data:
                break  # later sections (bootstrap statistics) have a different layout
            continue
        seen_data = True
        frag, frames = parse_perc_line(line)
        for frame, values in enumerate(frames):
            traces[frame].append({"x": [3 * i for i in range(len(values))], "y": values, "type": "bar", "name": frag})
    return traces


def load_offset_results(folder):
    """Chart data for a finished offset job. Raises FileNotFoundError if the job has no results."""
    with open(os.path.join(folder, OFFSETS_FILE)) as f:
        sections = read_sections(f, (OFFSETS, NUMBER_OF_GENES, NUMBER_OF_READS))
    with open(os.path.join(folder, PERC_FILE)) as f:
        offset_pct = offset_distribution(f)

    probable_offsets = [row + ["NA"] * (1 + FRAMES - len(row)) for row in sections[OFFSETS]]
    return {
        "offsets": probable_offsets,
        "frag_size_hist": fragment_size_histogram(sections[NUMBER_OF_READS]),
        "offset_pct": offset_pct,
        "genes": sections[NUMBER_OF_GENES],
    }
