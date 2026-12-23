# develop algorithm to get start-end of each node in the target assembly
import re
import pysam
import gzip
import sys
import walks_config
from pathlib import Path

def cigar_function(path, strand, start, end, path_start, path_end, path_length, cigar, assembly, nodelist):
    '''
    this script is to get the start and end locus of each node in the target assembly, 
    it takes a line (one path) from the mapping file as input, and output a dictionary 
    with a list of node IDs in the path and their associated coordinates in the target assembly.

    The output format is: {nodeID: "assembly:strand:node_strand:start-end"}
    for example: {
        123: "CHM13#0#chr1:+:1000-2000",
        456: "CHM13#0#chr1:-:3000-4000"
        ...
    }
    '''
    
    """
    Definition & Backgrounds:
    In the case of minigraph, we map the target assembly back to the graph (path)
    - path start: where in the path the mapping starts. Given in mapping file (seventh entry)
    - start: the start locus in the target assembly of the sequence we are mapping with. Given in mapping file (third entry)
    - node start: the start locus of each node in the target assembly. We are trying to calculate this.
    
    0   1   2   3           4   5   6   7   8   9   10
    A   C   T   A           T   C   C   A   T   C   G
            T   A   C   G   T   C   C   A   T
    98  99  100 101 102 103 104 105 106 107 108 109 110
    path_start = 2
    start = 100
    node_start(ACT) = -1
    node_start(ATCC) = 101
    node_start(ATCG) = 107
    """
    
    cigar_parts = re.split(r'([=IXD])', cigar)[:-1]
    path_parts = re.split(r'([><])', path)[1:]
    # NOTE(duplication is not considered): we delete these lines because we stopped consider duplications. keep the output raw
    # to allow downstream analysis to decide how to filter them.
    # nodes_region = {}
    nodes_region = []
    node_start = -1
    node_end = -1 
    for i in range(1, len(path_parts), 2):
        node = int(path_parts[i])
        node_strand = path_parts[i-1]

        node_length = None
        for node_line in nodelist.fetch('.', node-1, node):
            cols = node_line.split("\t")
            node_length = int(cols[4]) - int(cols[3])
        if node_length is None:
            raise ValueError(f"node {node} not found in node index")

        if strand == "+":
            if i == 1:
                remaining_length = node_length - path_start
                node_end = start
            else:
                remaining_length = node_length
                node_start = node_end
            while remaining_length > 0 and node_end < end:
                cigar_num = int(cigar_parts[0])
                cigar_sign = cigar_parts[1]
                if cigar_sign in ["=", "X"]:
                    if remaining_length - cigar_num >= 0:
                        node_end += cigar_num
                        remaining_length -= cigar_num
                        # need to clear cigar_num
                    else:
                        node_end += remaining_length
                        cigar_num -= remaining_length
                        cigar_parts[0] = cigar_num
                        remaining_length = 0
                        break
                elif cigar_sign == "D":
                    if remaining_length - cigar_num >= 0:
                        remaining_length -= cigar_num
                    else:
                        cigar_num -= remaining_length
                        cigar_parts[0] = cigar_num
                        remaining_length = 0
                        break
                elif cigar_sign == "I":
                    node_end += cigar_num
                else:
                    print("unknown CIGAR string")
                del cigar_parts[:2]
            # NOTE(duplication is not considered)
            # nodes_region[node].append(f"{assembly}:{strand}:{node_strand}:{node_start}-{node_end}")
            nodes_region.append(f"{node}\t{assembly}:{strand}:{node_strand}:{node_start}-{node_end}")

        else:
            if i == 1:
                remaining_length = node_length - (path_length - path_end)
                node_start = end
            else:
                remaining_length = node_length
                node_end = node_start
            while remaining_length > 0 and len(cigar_parts) > 0:
                cigar_num = int(cigar_parts[0])
                cigar_sign = cigar_parts[1]
                if cigar_sign in ["=", "X"]:
                    if remaining_length - cigar_num >= 0:
                        node_start -= cigar_num
                        remaining_length -= cigar_num
                        # need to clear cigar_num
                    else:
                        node_start -= remaining_length
                        cigar_num -= remaining_length
                        cigar_parts[0] = cigar_num
                        remaining_length = 0
                        break
                elif cigar_sign == "D":
                    if remaining_length - cigar_num >= 0:
                        remaining_length -= cigar_num
                    else:
                        cigar_num -= remaining_length
                        cigar_parts[0] = cigar_num
                        remaining_length = 0
                        break
                elif cigar_sign == "I":
                    node_start -= cigar_num
                else:
                    print("unknown CIGAR string")
                del cigar_parts[:2]
            # nodes_region[node].append(f"{assembly}:{strand}:{node_strand}:{node_start}-{node_end}")
            nodes_region.append(f"{node}\t{assembly}:{strand}:{node_strand}:{node_start}-{node_end}")
    return nodes_region

def regionToNodeId(mapping_p, mapping_by_id_p, region_list_p):
    """
    This function is copied from filter.py. Convert mapping file with path in region format to 
    mapping file with path in node ID format

    Input:  path to mapping file with path in region format
            path to output mapping file with path in node ID format
            path to region list file (tabix indexed)
    Output: create mapping file in ID format
    """
    input_region_file = open(mapping_p, "r")
    output_id_file = open(mapping_by_id_p, "w")
    tabix = pysam.TabixFile(str(region_list_p))
    for line in input_region_file:
        parts = line.strip().split("\t")
        path_list = re.split(r'([<>])', parts[5])[1:]
        path_processed = ""
        # print(f"path components are: {path_components}")
        for i in range(1, len(path_list), 2):
            path = path_list[i]
            path_strand = path_list[i-1]
            path_assembly = path.split(":")[0]
            path_start, path_end = map(int, path.split(":")[1].split("-"))
            
            #TODO check if these 2 lines are necessary
            # if path_start == 0 or path_end == 0:
            #     print(f"subpath before processing: {path_assembly}, {str(path_start)}, {str(path_end)}")
            subpath = ""
            nodelist = []
            startlist = []
            endlist = []
            for region in tabix.fetch(path_assembly, path_start, path_end):
                region_parts = region.strip().split("\t")
                if int(region_parts[2]) == path_end:
                    break
                nodelist.append(region_parts[0])
                startlist.append(region_parts[2])
                endlist.append(region_parts[3])
            if not nodelist:
                raise ValueError(f"no nodes found for {path_assembly}:{path_start}-{path_end}")
            if not(int(startlist[0]) == path_start and int(endlist[-1]) == path_end):
                raise Exception("start loc or end loc doesn't match between path and region")
            if path_strand == ">":
                for node in nodelist:
                    subpath += ">" + node
                # if path_start == 0 or path_end == 0:
                    # print(subpath)
            elif path_strand == "<":
                for node in reversed(nodelist):
                    subpath += "<" + node
                # if path_start == 0 or path_end == 0:
                    # print(subpath)
            else:
                raise Exception("unrecognized subpath strand")
            path_processed += subpath
        parts[5] = path_processed
        output_line = "\t".join(parts) + "\n"
        output_id_file.write(output_line)
    output_id_file.close()
    
def generateCoordinates(mapping_by_id_p, coord_output_p, region_list_by_node_indexed_p):
    """
    this function takes the mapping file with path in node ID format as input, and output the coordinates of each node in the target assembly

    Input:  path to mapping file with path in node ID format
            path to output coordinate file
            path to walks file (tabix indexed) - for the CIGAR function
    Output: create coordinate file which has each node's coordinate in the target assembly.
    """
    mapping_by_id_file = open(mapping_by_id_p, "r")
    output_file = open(coord_output_p, "w")
    nodelist = pysam.TabixFile(str(region_list_by_node_indexed_p))
    for line in mapping_by_id_file:
        parts = line.strip().split("\t")
        assembly = parts[0]
        start = int(parts[2])
        end = int(parts[3])
        seq_length = end-start
        if seq_length <= walks_config.MIN_ALIGNMENT_LEN:
            continue
        path = parts[5]
        path_length = int(parts[6])
        path_start = int(parts[7])
        path_end = int(parts[8])
        strand = parts[4]
        cigar = next(p.split(":", 2)[2] for p in parts[12:] if p.startswith("cg:Z:"))

        write_node_region = cigar_function(path, strand, start, end, path_start, path_end, path_length, cigar, assembly, nodelist)
        write_node_region_length = len(write_node_region)
        write_node_region_count = 0
        for write_node in write_node_region:
            if write_node_region_count == 0:
                output_file.write(f" \t{write_node}\tstart\n")
            elif write_node_region_count == write_node_region_length - 1:
                output_file.write(f" \t{write_node}\tend\n")
            # if this node is neither the first nor the last, add it to coordinate file with a placeholder in the last column
            else:
                output_file.write(f" \t{write_node}\t.\n")
            write_node_region_count += 1
    output_file.close()        
    

def main(in_asm_seq_file_name_batch):
    """
    Parameters
    ----------
    in_asm_seq_file_name: string
        path to a .txt file with list of assembly .fa file names
    
    Returns
    ----------
    writes to out_walks
    """
    assembly_name_list_file = open(in_asm_seq_file_name_batch, "r")
    for line in assembly_name_list_file:
        assembly_name_prefix = line.strip()[0:-3]
        
        print(f"processing assembly {assembly_name_prefix}...")
        
        # prepare the input and output file paths for each assembly
        mapping_p = walks_config.DATA_MAPPING / f"{assembly_name_prefix}_mapping.gaf"
        mapping_by_id_p = walks_config.DATA_MAPPING_BY_ID / f"{assembly_name_prefix}_mapping_by_id.gaf"
        coord_output_p = walks_config.DATA_COORD / f"{assembly_name_prefix}_coordinate.txt"
        
        print(f"......converting region-format mapping file to ID-format mapping file for assembly {assembly_name_prefix}")
        regionToNodeId(mapping_p, mapping_by_id_p, walks_config.PER_NODE_META_BY_ASM_TBX)
        print(f"......generating coordinates file for assembly {assembly_name_prefix}")
        generateCoordinates(mapping_by_id_p, coord_output_p, walks_config.PER_NODE_META_BY_NODE_TBX)
        print(f"......finished processing {assembly_name_prefix}")

if __name__ == "__main__":
    main(sys.argv[1])