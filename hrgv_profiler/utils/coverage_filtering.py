#!/usr/bin/env python3

import os, sys
import pandas as pd
import numpy as np
from multiprocessing import Process
import argparse
import logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

def make_dicts(nodes_file):
    with open(nodes_file, 'r') as infile:
        # make a child to parent dictionary
        # and a taxid to rank dictionary
        child_to_parent = {}
        taxid_to_rank = {}
        for line in infile:
            line=line.rstrip('\n').split('\t')
            child, parent, rank = line[0], line[2], line[4]
            child_to_parent[child] = parent
            taxid_to_rank[child] = rank
    return child_to_parent, taxid_to_rank


def taxid_to_desired_rank(taxid, desired_rank, child_parent, taxid_rank):
    # look up the specific taxid,
    # build the lineage using the dictionaries
    # stop at the desired rank and return the taxid
    lineage = [[taxid, taxid_rank[taxid]]]
    if taxid_rank[taxid] == desired_rank:
        return taxid
    child, parent = taxid, None
    if child == '0':
        return 'unclassified'
    while not parent == '1':
        # look up child, add to lineage
        parent = child_parent[child]
        rank = taxid_rank[parent]
        lineage.append([parent, rank])
        if rank == desired_rank:
            return parent
        child = parent # needed for recursion
    raise ValueError('Taxid %s has no ancestor at rank %s' % (taxid, desired_rank))

def filter_kraken_reports(t, kraken_report_list, kraken_db, cutoff, rank, rank_name, spk_taxid):
    max_cov_cutoff = cutoff
    max_minimizers_cutoff = 0.0
    for kraken_report in kraken_report_list:
        kraken_file = pd.read_csv(kraken_report, sep="\t", names=['fraction','fragments', 'assigned','minimizers','uniqminimizers', 'classification_rank','ncbi_taxa','scientific name'])
        inspect_fname = kraken_db + '/inspect.out'
        inspect_file = pd.read_csv(inspect_fname, sep="\t", names=['frac','minimizers_clade', 'minimizers_taxa', 'rank','ncbi_taxonomy','sci_name'])

        kraken_file = kraken_file.merge(inspect_file,left_on='ncbi_taxa', right_on='ncbi_taxonomy')
        # calculate coverage (here, uniquminimizers : the count of directly assigned minimizers in taxa, and minimizedr_taxa : the count of all minimizers unique to the taxa)
        kraken_file['cov'] = kraken_file['uniqminimizers']/kraken_file['minimizers_taxa']

        # assign coverage as NA if there are fewer than 5 minimizers assigned to this taxon
        kraken_file.loc[kraken_file.minimizers_taxa < 5,'cov']=np.nan

        # filter kraken_file to specified rank only
        rank_kraken = kraken_file.copy()[kraken_file['classification_rank'].str.startswith(rank, na=False)]

        # add a column for rank level taxid - use functions defined above
        child_parent, taxid_rank = make_dicts(kraken_db + '/taxonomy/nodes.dmp')
        #rank_kraken[rank + '_level_taxa'] = rank_kraken.apply(lambda x: taxid_to_desired_rank(str(x['ncbi_taxonomy']), rank_name, child_parent, taxid_rank), axis=1)
        rank_kraken[rank + '_level_taxa'] = rank_kraken.apply(lambda x: taxid_to_desired_rank(str(x['ncbi_taxonomy']), rank_name, child_parent, taxid_rank), axis=1)
        rank_kraken.to_csv(kraken_report + "." + rank + ".cov%s" % cutoff, sep="\t", index=False)


        with open(kraken_report + "." + rank + ".cov%s" % cutoff,  "r") as infile:
            header = infile.readline().rstrip("\n").split("\t")
            unique_minimizers_col, cov_col, taxa_col, rank_col, taxid_col = \
            None, None, None, None, None

            for i in range(len(header)):
                if header[i] == "cov":
                    cov_col = i
                elif header[i] == "%s_level_taxa" % rank:
                    taxa_col = i
                elif header[i] == "rank":
                    rank_col = i
                elif header[i] == "uniqminimizers":
                    unique_minimizers_col = i
                elif header[i] == "ncbi_taxa":
                    taxid_col = i

            assert unique_minimizers_col != None
            assert cov_col != None
            assert taxa_col != None
            assert rank_col != None
            assert taxid_col != None

            rank_to_superkingdom = {}
            rank_genome_info = {}

            i = 0
            for line in infile:
                i +=1
                line=line.rstrip("\n").split("\t")

                unique_minimizers, cov, rank_taxid, rank, taxid = \
                int(line[unique_minimizers_col]), line[cov_col], line[taxa_col], line[rank_col], \
                line[taxid_col]

                if cov == "":
                    cov = 0.0
                else:
                    cov = float(cov)

                superkingdom = taxid_to_desired_rank(rank_taxid, "Superkingdom", child_parent, taxid_rank)
                rank_to_superkingdom[rank_taxid] = superkingdom

                if not rank_taxid in rank_genome_info:
                    rank_genome_info[rank_taxid] = [[taxid, cov, rank, unique_minimizers]]
                else:
                    rank_genome_info[rank_taxid].append([taxid, cov, rank, unique_minimizers])
        rank_to_keep = set()
        taxid_to_lowest_rank = {}
        out_fname = kraken_report + "." + rank + ".filtering_decisions.cov%s.txt" % cutoff
        with open(out_fname, "w") as outfile:
            header = [rank_name+"_taxid", 'superkingdom', 'max_cov', 'max_uniq_minimizers', 'kept']
            outfile.write('\t'.join(header) + '\n')
            for r in rank_genome_info:
                lines_to_consider = rank_genome_info[r]
                relevant_coverages, relevant_unique_minimizer_vals = [], []
                for i in range(len(lines_to_consider)):
                    taxid_to_lowest_rank[lines_to_consider[i][0]] = "False"
                    if i == (len(lines_to_consider) -1):
                        relevant_coverages.append(lines_to_consider[i][1])
                        relevant_unique_minimizer_vals.append(lines_to_consider[i][3])
                        taxid_to_lowest_rank[lines_to_consider[i][0]] = "True"
                    else:
                        this_rank = lines_to_consider[i][2]
                        next_rank = lines_to_consider[i+1][2]
                        if this_rank == rank:
                            continue
                            assert len(next_rank) > len(this_rank)
                        else:
                            if int(this_rank[1:]) < int(next_rank[1:]):
                                continue
                            else:
                                relevant_coverages.append(lines_to_consider[i][1])
                                relevant_unique_minimizer_vals.append(lines_to_consider[i][3])
                                taxid_to_lowest_rank[lines_to_consider[i][0]] = "True"
                max_cov = max(relevant_coverages)
                max_minimizers = max(relevant_unique_minimizer_vals)
                superkingdom = rank_to_superkingdom[r]

                if spk_taxid == "1" or superkingdom == spk_taxid:
                    if (max_cov >= max_cov_cutoff) and (max_minimizers >= max_minimizers_cutoff):
                        rank_to_keep.add(r)
                else:
                    rank_to_keep.add(r)
                if r in rank_to_keep:
                    keep = "True"
                else:
                    keep = "False"
                outfile.write("\t".join([r, superkingdom, str(max_cov), str(max_minimizers), keep]) + "\n")

        with open(kraken_report, "r") as infile:
            with open(kraken_report + "." + rank + ".cov%s.filtered.tsv" % cutoff, "w") as outfile:
                for line in infile:
                    line = line.rstrip("\n").split("\t")
                    if line[5].startswith(rank):
                        rank_taxid = taxid_to_desired_rank(line[6], rank_name, child_parent, taxid_rank)
                        if rank_taxid in rank_to_keep:
                            outfile.write("\t".join(line) + "\n")
                    else:
                        outfile.write("\t".join(line) + "\n")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Filter Kraken reports based on coverage and minimizer thresholds.")
    parser.add_argument("-i", "--report_list", help="File containing list of Kraken report files")
    parser.add_argument("-d", "--database", help="kraken2 database path")
    parser.add_argument("-t", "--threads", type=int, help="Number of threads to use")
    parser.add_argument("-c", "--coverage", type=str, help="Comma separated coverage cutoff values (0 to 1, e.g., 0.1,0.2). Default: 0.1", default="0.1")
    parser.add_argument("-r", "--rank", default="S1", help="Taxonomic rank to filter on (default: S1 for strain)")
    parser.add_argument("-n", "--rank_name", default="Strain", help="Taxonomic rank name to filter on (default: Strain)")
    parser.add_argument("-s", "--superkingdom_taxid", default="2", help="Superkingdom taxid to apply coverage filter (default: 2 for Viruses)")
    args = parser.parse_args()

    rpt_list = [i.strip() for i in open(args.report_list)]
    db = args.database
    threads = args.threads
    covs = [float(c) for c in args.coverage.split(",")]
    rank = args.rank
    rank_name = args.rank_name
    spk_taxid = args.superkingdom_taxid
    for cov in covs:
        logger.info("===================== (◍'ᗜ'◍) =======================")
        logger.info("The number of threads: %s |•̅ᴥ•̅)و" % threads)
        logger.info("The numberof kraken reports: %s |•̅ᴥ•̅)و" % len(rpt_list))
        logger.info("Starting filtering kraken reports at %s coverage cutoff |•̅ᴥ•̅)و" % cov)
        logger.info("Starting rank : %s (%s)" % (rank_name, rank))
        procs = []
        for t in range(threads):
            sub_prt = rpt_list[t::threads]
            proc = Process(target=filter_kraken_reports, args=(t, sub_prt, db, cov, rank, rank_name, spk_taxid))
            proc.start()
            procs.append(proc)
        for proc in procs:
            proc.join()
            if proc.exitcode != 0:
                raise RuntimeError("Coverage worker failed with exit code %s" % proc.exitcode)
        logger.info("Finished filtering kraken reports at %s coverage cutoff |•̅ᴥ•̅)و" % cov)
        logger.info("===================== ✺◟(＾∇＾)◞✺ =======================")
