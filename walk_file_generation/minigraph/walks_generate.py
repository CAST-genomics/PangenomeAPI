import json
import pysam
import multiprocessing
from pathlib import Path
import math
import walks_config
import sys

# ======================================================================
# Part 1: collect per-assembly coordinates into one summary
# ======================================================================
def coordinatesCheck(coordinates_file_p):
    """
    this method will take the path of a coordinate file, and return the coordinates of each node
    within the same assembly. start and end nodes of each path will not be considered.

    input: path of a coordinate file
    output: {node_id: [coordinate, ...]} for this coordinate file
    """
    coord_record = {}
    with open(coordinates_file_p, "r") as f:
        for line in f:
            parts = line.strip().split("\t")
            node_id = parts[0]
            node_coor = parts[1]
            start_or_end = parts[2]
            if start_or_end == "start" or start_or_end == "end":
                continue
            if node_id not in coord_record:
                coord_record[node_id] = [node_coor]
            else:
                coord_record[node_id].append(node_coor)
    return coord_record


def createCoordinatesSummary(coordinate_file_dir_p, coordinate_json_file_p, all_assembly_name_file_p):
    """
    This file helps us to go through all the coordinate files, record everything in a dictionary, and then dump the dictionary into a json file

    input:
        - coordinate_file_dir_p: directory of the per-assembly coordinate files
        - coordinate_json_file_p: path to the output json file
        - all_assembly_name_file_p: json file mapping assembly id to file prefix
    """
    # this dic will store the dictionary of coordinates file from all the assemblies.
    all_assembly_coord_records = {}

    # iterate through assembly name list, for each assembly, we get its coordinate file, run coordinatesCheck on their coordinate
    # file to store the coordinates information in a dictionary. Then we add this dictionary to all_assembly_coord_records with the
    # assembly name as the key.
    with open(all_assembly_name_file_p, "r") as f:
        all_assembly_name = json.load(f)

    for assembly_id, assembly_name in all_assembly_name.items():

        # skip HG38 has we do not have coordinate file for HG38
        if assembly_id == "GRCh38#0":
            continue

        else: 
            coordinates_file_p = coordinate_file_dir_p / f"{assembly_name}_coordinate.txt"
            if not coordinates_file_p.exists():
                continue
            coord_record = coordinatesCheck(coordinates_file_p)
            all_assembly_coord_records[assembly_id] = coord_record

    with open(coordinate_json_file_p, "w") as f:
        json.dump(all_assembly_coord_records, f)


# ======================================================================
# Part 2: add assembly coordinates to the walks file
# ======================================================================
def addCoordinatesToWalks(coordinates_summary_file_p, walks_file_p, walks_file_output_p):
    """
    this method takes the coordinates summary and the demo walks file, and writes a walks file with
    the coordinates of each node in every assembly.

    the coordinates of all assemblies are stored in dictionaries, one for each assembly. This was tested to take around
    30GB of RAM space. We go through the walks file line by line, add the coordinates information for each assembly,
    add the default assembly if it was not captured by the mapping, and write the lines to an updated walks file.

    walks file output format:
    place_holder    node_id     default_coor    non_duplicated_assembly_list    duplicated_assembly_list
    .   100     GRCh38#0#chr1:2000-3000     HG00099#1#SHNCOAVS|+:>:2300-3300    HG00099#1|SHNCOAVS$+:>:2300-3300|contig$+:>:4300-5300
    """
    # now we go through the walks file line by line, and for each line, we go through all the assembly coordinates records, for each assembly, we
    # check if the node exist. If it does, we add the coordinates information and nodes to the line.
    walks_file = open(walks_file_p, "r")
    walks_file_output = open(walks_file_output_p, "w")

    with open(coordinates_summary_file_p, "r") as f:
        all_assembly_coord_records = json.load(f)

    for line in walks_file:
        parts = line.strip().split("\t")
        node_id = parts[1]
        default_coord = parts[2]
        default_sample = default_coord.split(":")[0].split("#")[0]
        default_haplo = default_coord.split(":")[0].split("#")[1]
        default_contig = default_coord.split(":")[0].split("#")[2]
        default_start = int(default_coord.split(":")[1].split("-")[0])
        default_end = int(default_coord.split(":")[1].split("-")[1])
        
        # list of assemblies this node is in
        # {sample#haplo#contig:{coordinate: .}}
        # {HG00099#1#SHNCOAVS:{+:>:2300-3300: .}}
        assembly_coord_dict = {}

        # list of assemblies this node is in (for duplicated coordinates: node has 2 coordinates in this assembly)
        # {sample#haplo:{coordinate1: [contig1, .], coordinate2: [contig2, .]}}
        # {
        #   HG00099#1:
        #       {
        #           +:>:2300-3300: [SHNCOAVS, .],
        #           +:>:4300-5300: [SHNCOAVS, .]
        #       }
        # }
        duplicated_coord_dict = {}

        for assembly_id, coord_record in all_assembly_coord_records.items():

            # check if this node is in this assembly, if yes, add the assembly and its corresponding coordinate
            # into the walks file
            if node_id in coord_record:

                if len(coord_record[node_id]) == 1 or assembly_id == f"{default_sample}#{default_haplo}":
                    # for each contig:coordinate in coordinate record of this node in this assembly
                    # even though we used the for loop, there's only one record for each coord_record of this node_id
                    for record in coord_record[node_id]:
                        if assembly_id == f"{default_sample}#{default_haplo}":
                            # NOTE: even if the mapped result may have the strand information of this assembly, we deleted them by only
                            # considering the default coordinates. If we happens to need them in the future, we will have to come back
                            assembly_contig_id = f"{default_sample}#{default_haplo}#{default_contig}"
                            coord = f".:.:{default_start}-{default_end}"
                        else:
                            parts = record.split(":")
                            assembly_contig_id = parts[0]
                            coord = ":".join(parts[1:])

                        # since there's no duplicated coordinate in the assembly, the key of the dictionary can be assembly contig name,
                        # and we establish it here
                        assembly_coord_dict[assembly_contig_id] = {}
                        assembly_coord_dict[assembly_contig_id][coord] = "."


                elif len(coord_record[node_id]) > 1:
                    # creat a dictionary for this assembly to record duplicated coordinates
                    # since the contig maybe different between the 2 coordinates (tested to be true), the key of the dict is
                    # assembly id instead of assembly contig id
                    duplicated_coord_dict[assembly_id] = {}

                    # for each contig:coordinate in coordinate record of this node in this assembly
                    for record in coord_record[node_id]:
                        parts = record.split(":")
                        assembly_contig_id = parts[0]
                        contig = assembly_contig_id.split("#")[-1]
                        coord = ":".join(parts[1:])

                        duplicated_coord_dict[assembly_id][coord] = [contig, "."]

        # if the default assembly coordinate was not captured by the mapping method and thus was not recorded in assembly list above
        # we will manually add this default assembly
        if f"{default_sample}#{default_haplo}#{default_contig}" not in assembly_coord_dict:
            assembly_contig_id = f"{default_sample}#{default_haplo}#{default_contig}"
            coord = f".:.:{default_start}-{default_end}"

            assembly_coord_dict[assembly_contig_id] = {}
            assembly_coord_dict[assembly_contig_id][coord] = "."


        # so far we have gathered all the information of this node. We can turn the duplicated and non duplicated assemblies coordinates
        # dictionary into strings, add to the walks line, and add this line to the output walks file
        assembly_coord_str = ""
        duplicated_coord_str = ""

        for assembly_contig_id, coord_detail in assembly_coord_dict.items():
            for coord, pclai_str_placeholder in coord_detail.items():
                assembly_coord_str = f"{assembly_coord_str},{assembly_contig_id}|{coord}"

        for assembly_id, coord_detail in duplicated_coord_dict.items():
            # "...,HG00544#2"
            duplicated_coord_str = f"{duplicated_coord_str},{assembly_id}"
            for coord, contig_and_pclai_str_placeholder in coord_detail.items():
                contig = contig_and_pclai_str_placeholder[0]
                # # "...,HG00544#2|...|CM089383.1$+:>:4300-5300"
                duplicated_coord_str = f"{duplicated_coord_str}|{contig}${coord}"

        # delete leading commas
        assembly_coord_str = assembly_coord_str[1:]
        duplicated_coord_str = duplicated_coord_str[1:]

        if not duplicated_coord_dict:
            duplicated_coord_str = "."

        # write full line to new walks file
        walks_file_output.write(f".\t{node_id}\t{default_coord}\t{assembly_coord_str}\t{duplicated_coord_str}\n")


# ======================================================================
# Part 3: add PCLAI to the walks file
# ======================================================================
"""
Overview:
    1. how pclais are calculated and presented
        - add both hg38 pclai and asm pclai
            - NOTE: chm13 has hg38 coord bed but doesn't have asm_coord bed
        - each pca point has 6 entrys - x, y, r, g, b, confidence score
        - algorithm for impainting:
            - if node doesn't span any windows, we take the closest window before and after this node, test if
            the euclidean_distance between these 2 windows is under the threshold x = 0.105. if yes, then we take the
            average to color this node, otherwise leave the node grey
            - if node spans 2 windows, we first test if the euclidean_distance is under the threshold x = 0.105
            if yes, then we take the average. If not, we skip this node, and it will be greyed out in the visualization
            - if node spans more than 2 windows, we print out the node name, assembly, number of windows this node goes through,
            and the pca coordinates and rgb value of these windows
    2. Code organization
        - pclai() is used as a intermediate step, it takes one assembly contig of one node, filter out assemblies that don't
          have a bed file, and calls paintPclai() twice for hg38 coord and asm coord
        - paintPclai() applies impainting method and gets exact pclai value

Output format:
    #place_holder    #node_id     #default_coor    #non_duplicated_assembly_list
    .   100     GRCh38#0#chr1:2000-3000     HG00099#1#SHNCOAVS|+:>:2300-3300|hg38:x:y:r:g:b:score|asm:x:y:r:g:b:score,...
    #duplicated_assembly_list
    HG00099#1|SHNCOAVS$+:>:2300-3300$hg38:x:y:r:g:b:score$asm:x:y:r:g:b:score|contig$+:>:4300-5300$hg38:x:y:r:g:b:score$asm:x:y:r:g:b:score, ...
    - score for single window node is the confidence score, score for multi-window node is "impaint"
"""

def paintPclai(pclai_file_p, start, end, contig, coord, node_id):
    pclai_file = pysam.TabixFile(str(pclai_file_p))
    pclai_str = ""
    # this temporary list is used to store all the windows of this node. we will use it to process
    # the final painted pclai based on the number of windows stores inside
    temp_pclai_list = []
    if contig in pclai_file.contigs:
        for line in pclai_file.fetch(contig, start, end):
            parts = line.strip().split("\t")
            score = parts[4]
            x_coord, y_coord = parts[3].split("(")[1][:-1].split(",")
            r, g, b = parts[8].split(",")
            r = float(r)
            g = float(g)
            b = float(b)
            x_coord = float(x_coord)
            y_coord = float(y_coord)
            temp_pclai_list.append({
                "x": x_coord,
                "y": y_coord,
                "r": r,
                "g": g,
                "b": b,
                "score": score
            })

    # if this node didn't spans any window, we look for the window right before and after it
    if len(temp_pclai_list) == 0:
        left_line = ""
        right_line = ""
        if contig in pclai_file.contigs:
            for line in pclai_file.fetch(contig, 0, start - 1):
                left_line = line.strip()
            for line in pclai_file.fetch(contig, end + 1):
                right_line = line.strip()
                break
        # if this node has both left and right windows stored, we put into into temp_pclai_list
        # and use the same methods as node spanning 2 windows to determine its final pclai info
        if left_line != "" and right_line != "":
            for line in [left_line, right_line]:
                parts = line.split("\t")
                score = parts[4]
                x_coord, y_coord = parts[3].split("(")[1][:-1].split(",")
                r, g, b = parts[8].split(",")
                r = float(r)
                g = float(g)
                b = float(b)
                x_coord = float(x_coord)
                y_coord = float(y_coord)
                temp_pclai_list.append({
                    "x": x_coord,
                    "y": y_coord,
                    "r": r,
                    "g": g,
                    "b": b,
                    "score": score
                })

    # if node only spans 1 window, we record the pclai info of this window
    if len(temp_pclai_list) == 1:
        pclai_str = (
            f"{coord}:{temp_pclai_list[0]['x']}:{temp_pclai_list[0]['y']}:{temp_pclai_list[0]['r']}:"
            f"{temp_pclai_list[0]['g']}:{temp_pclai_list[0]['b']}:{temp_pclai_list[0]['score']}"
        )

    # if node spans 2 windows, we first test if the euclidean_distance is under the threshold x = 0.105
    # if yes, then we take the average. If not, we skip this node, and it will be greyed out in the visualization
    elif len(temp_pclai_list) == 2:
        x1 = temp_pclai_list[0]["x"]
        x2 = temp_pclai_list[1]["x"]
        y1 = temp_pclai_list[0]["y"]
        y2 = temp_pclai_list[1]["y"]
        euclidean_distance = math.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)
        if euclidean_distance <= 0.105:
            r1 = temp_pclai_list[0]["r"]
            r2 = temp_pclai_list[1]["r"]
            g1 = temp_pclai_list[0]["g"]
            g2 = temp_pclai_list[1]["g"]
            b1 = temp_pclai_list[0]["b"]
            b2 = temp_pclai_list[1]["b"]
            ave_x = (x1+x2)/2
            ave_y = (y1+y2)/2
            ave_r = (r1+r2)/2
            ave_g = (g1+g2)/2
            ave_b = (b1+b2)/2
            pclai_str = f"{coord}:{ave_x}:{ave_y}:{ave_r}:{ave_g}:{ave_b}:impainted"

    # for nodes that spans more than 2 windows, we currently don't record any pclai info and we grey out this node

    if pclai_str == "":
        pclai_str = f"{coord}:.:.:.:.:.:."

    return pclai_str


def pclai(pclai_file_prefix, hg38_start, hg38_end, asm_start, asm_end, assembly_contig_id, chromosome, node_id):
    """
    This method takes one assembly contig of one node and returns its hg38 pclai and asm pclai.
    If the pclai bed file of this assembly does not exist (or the node has no hg38 coordinate), that pclai is left empty (".").
    input:
        - pclai file prefix of the assembly
        - hg38 start and end of the node, and its hg38 chromosome ("" if the node is not on GRCh38)
        - asm start and end of the node
        - assembly contig id (HG01433#1#CM086481.1)
        - node id
    output:
        hg38_pclai, asm_pclai, each formatted like hg38:x:y:r:g:b:score / asm:x:y:r:g:b:score
    """
    hg38_pclai_file_p = walks_config.HG38_PCLAI_FOLDER / f"{pclai_file_prefix}.pclai_v1.1.grch38_coord.sorted.bed.gz"
    asm_pclai_file_p = walks_config.ASM_PCLAI_FOLDER / f"{pclai_file_prefix}.pclai_v1.1.asm_coord.sorted.bed.gz"

    if hg38_pclai_file_p.exists() and chromosome != "":
        hg38_pclai = paintPclai(hg38_pclai_file_p, hg38_start, hg38_end, chromosome, "hg38", node_id)
    else:
        hg38_pclai = "hg38:.:.:.:.:.:."

    if asm_pclai_file_p.exists():
        asm_pclai = paintPclai(asm_pclai_file_p, asm_start, asm_end, assembly_contig_id, "asm", node_id)
    else:
        asm_pclai = "asm:.:.:.:.:.:."

    return hg38_pclai,asm_pclai


def process_walk_line(line, all_assembly_name):
    """
    walks file output format:
    place_holder    node_id     default_coor    non_duplicated_assembly_list    duplicated_assembly_list
    .   100     GRCh38#0#chr1:2000-3000     HG00099#1#SHNCOAVS|+:>:2300-3300    HG00099#1|SHNCOAVS$+:>:2300-3300|contig$+:>:4300-5300
    """
    parts = line.strip().split("\t")
    node_id = parts[1]
    default_coord = parts[2]
    if default_coord.split("#")[0] == "GRCh38":
        chromosome = default_coord.split(":")[0].split("#")[2]
        hg38_start = int(default_coord.split(":")[1].split("-")[0])
        hg38_end = int(default_coord.split(":")[1].split("-")[1])
    else:
        chromosome = ""
        hg38_start = -1
        hg38_end = -1
    assembly_list_str = parts[3]
    duplicated_assembly_list_str = parts[4]

    assembly_list_lst = []
    duplicated_assembly_list_lst = []

    # parse non duplicated assembly line, for each assembly and its coordinate, call pclai() to get their pclai data. add pclai data into
    # single assembly coordinate string, and append all the adjusted assembly coordinate string into the assembly list list
    for non_duplicated_assembly in assembly_list_str.split(","):
        assembly_contig_id = non_duplicated_assembly.split("|")[0]
        assembly_id = f"{assembly_contig_id.split('#')[0]}#{assembly_contig_id.split('#')[1]}"
        coord_detail = non_duplicated_assembly.split("|")[1]
        asm_start = int(coord_detail.split(":")[-1].split("-")[0])
        asm_end = int(coord_detail.split(":")[-1].split("-")[1])

        pclai_file_prefix = all_assembly_name[assembly_id]
        hg38_pclai_str, asm_pclai_str = pclai(pclai_file_prefix, hg38_start, hg38_end, asm_start, asm_end, assembly_contig_id, chromosome, node_id)
        pclai_str = f"{hg38_pclai_str}|{asm_pclai_str}"

        assembly_list_lst.append(f"{assembly_contig_id}|{coord_detail}|{pclai_str}")

    # concatenate all the adjusted assembly information in the assembly list list to form the updated string
    assembly_list_str = ",".join(assembly_list_lst)

    if duplicated_assembly_list_str != ".":
        for duplicated_assembly_str in duplicated_assembly_list_str.split(","):
            duplicated_assembly_lst = duplicated_assembly_str.split("|")
            assembly_id = duplicated_assembly_lst[0]
            duplicated_assembly_updated = [assembly_id]
            for i in range(1, len(duplicated_assembly_lst)):
                duplicated_assembly = duplicated_assembly_lst[i]
                contig = duplicated_assembly.split("$")[0]
                coord_detail = duplicated_assembly.split("$")[1]
                asm_start = int(coord_detail.split(":")[-1].split("-")[0])
                asm_end = int(coord_detail.split(":")[-1].split("-")[1])
                assembly_contig_id = f"{assembly_id}#{contig}"

                pclai_file_prefix = all_assembly_name[assembly_id]
                hg38_pclai_str, asm_pclai_str = pclai(pclai_file_prefix, hg38_start, hg38_end, asm_start, asm_end, assembly_contig_id, chromosome, node_id)
                pclai_str = f"{hg38_pclai_str}${asm_pclai_str}"

                duplicated_assembly_updated.append(f"{contig}${coord_detail}${pclai_str}")
            duplicated_assembly_list_lst.append("|".join(duplicated_assembly_updated))

        duplicated_assembly_list_str = ",".join(duplicated_assembly_list_lst)

    return f".\t{node_id}\t{default_coord}\t{assembly_list_str}\t{duplicated_assembly_list_str}\n"

def addPclaiToWalksMultiProcessing(walks_file_p, walks_file_output_p, all_assembly_name_file_p, max_cpus: int = 1):
    """
    This method takes the walks file with coordinates for all assemblies. For each assembly coordinate in
    assembly list, it fetches pclai information from the corresponding bed files. Processing is done in
    parallel using a multiprocessing pool. The caller can supply a maximum number of CPUs to use; if
    not provided the function will default to 16 or the number of available CPUs, whichever is smaller.
    """
    # load assembly name mapping once
    with open(all_assembly_name_file_p, "r") as f:
        all_assembly_name = json.load(f)

    # read all lines up front; this assumes the file fits in memory
    with open(walks_file_p, "r") as f:
        lines = f.readlines()

    # determine number of workers capped by max_cpus and available CPUs
    available = multiprocessing.cpu_count()
    workers = min(max_cpus, available)
    if workers <= 0:
        workers = 1

    print(f"Actual number of CPU used: {workers}")
    with multiprocessing.Pool(processes=workers) as pool:
        results = pool.starmap(process_walk_line, [(line, all_assembly_name) for line in lines])

    with open(walks_file_output_p, "w") as f:
        for result in results:
            f.write(result)


# ======================================================================
# Paths and calls as run for release 2
# ======================================================================
createCoordinatesSummary(walks_config.DATA_COORD, walks_config.COORD_SUMMARY, walks_config.ALL_ASM_LOOKUP)
addCoordinatesToWalks(walks_config.COORD_SUMMARY, walks_config.DEMO_WALK, walks_config.WALK_INTERM)
addPclaiToWalksMultiProcessing(walks_config.WALK_INTERM, walks_config.WALK_FINAL, walks_config.ALL_ASM_LOOKUP, int(sys.argv[1]))
