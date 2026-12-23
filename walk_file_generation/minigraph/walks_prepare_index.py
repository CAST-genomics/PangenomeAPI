import walks_config
import os
import shutil
import sys
import multiprocessing


def parse_s_line(line):
    parts = line.strip().split("\t")
    node_id = parts[1][1:]
    tags = parts[3:]
    so = None
    ln = None
    sn = None
    for tag in tags:
        tag_name, tag_type, tag_value = tag.strip().split(":", 2)
        if tag_name == "LN":
            ln = int(tag_value)
        if tag_name == "SN":
            sn = tag_value
        if tag_name == "SO":
            so = int(tag_value)
    if so is None:
        raise ValueError("missing SO tag")
    if sn is None:
        raise ValueError("missing SN tag")
    if ln is None:
        raise ValueError("missing LN tag")

    if sn.startswith("chr"):
        asm = f"GRCh38#0#{sn}"
        asm_raw = f"GRCh38#0#{sn}"
    else:
        sample, assembly, contig = sn.split("#")
        asm_raw = sn
        asm = sn
        if "." in sample:
            asm = f"{sample.split('.')[0]}#{assembly}#{contig}"
    return (
        f".\t{node_id}\t{asm}:{so}-{so+ln}\n",
        f".\t{node_id}\t{asm}\t{so}\t{so+ln}\n",
        f"{node_id}\t{asm_raw}\t{so}\t{so+ln}\n",
    )


def process_chunk(args):
    """Handle every line that starts in [chunk_start, chunk_end); write three part files."""
    in_mini_ref, chunk_start, chunk_end, idx, out_paths = args
    part_paths = [f"{p}.part{idx:03d}" for p in out_paths]
    with open(in_mini_ref, "rb") as f, \
         open(part_paths[0], "w") as demo_walk, \
         open(part_paths[1], "w") as by_node, \
         open(part_paths[2], "w") as by_asm:
        if chunk_start > 0:
            f.seek(chunk_start - 1)
            f.readline()          # move to the first line that starts at or after chunk_start
        while f.tell() < chunk_end:
            line = f.readline()
            if not line:
                break
            if line.startswith(b"S\t"):
                w, n, a = parse_s_line(line.decode())
                demo_walk.write(w)
                by_node.write(n)
                by_asm.write(a)
    return part_paths


def create_demo_walk(in_mini_ref, out_demo_walk, n_proc=8):
    out_paths = [out_demo_walk, walks_config.PER_NODE_META_BY_NODE, walks_config.PER_NODE_META_BY_ASM]
    size = os.path.getsize(in_mini_ref)
    bounds = [size * i // n_proc for i in range(n_proc + 1)]
    jobs = [(in_mini_ref, bounds[i], bounds[i + 1], i, out_paths) for i in range(n_proc)]

    with multiprocessing.Pool(processes=n_proc) as pool:
        all_parts = pool.map(process_chunk, jobs)   # results come back in chunk order

    # join the parts in chunk order, so the output matches the single-process version
    for k, final_path in enumerate(out_paths):
        with open(final_path, "w") as out:
            for parts in all_parts:
                with open(parts[k]) as p:
                    shutil.copyfileobj(p, out)
                os.remove(parts[k])


if __name__ == "__main__":
    n_proc = int(sys.argv[1])
    create_demo_walk(walks_config.MINIGRAPH_REFERENCE_V2, walks_config.DEMO_WALK, n_proc=n_proc)
