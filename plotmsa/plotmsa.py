import os
import numpy as np
import argparse
import Bio.AlignIO
from subprocess import call
from plotmsa import plotting
from plotmsa import coverage
from plotmsa.util import *


def get_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fa",
                        help=("MSA file in fasta format or name of the "
                              "fasta to align"), required=True)
    parser.add_argument("--bed",
                        help="Bedfile that was used to compute the MSA",
                        required=True,
                        default="")
    parser.add_argument("--cov",
                        help="BAM, BED or BigWig file with coverage data",
                        required=False, nargs="+", default=[])
    parser.add_argument("--out", help="Output name", default="plotmsa.pdf")
    parser.add_argument("--filter",
                        help=("Filter out columns with this percent of"
                              "gap [0-1] (def 0.85)"),
                        type=float, default=0.85)
    parser.add_argument("--cmap", help="Colormap to use", default=None)
    parser.add_argument("--title", help="Title of the plot", default="")
    parser.add_argument("--cov_export", help="Export a text file with coverage data",
                        action="store_true")
    parser.add_argument("--cov_only", help="Don't plot the MSA, only the coverages and conservation",
                        action="store_true")
    parser.add_argument("--max_seq",
                        help="Set the maximum number of seq (debug)",
                        default="all")
    parser.add_argument("--smoothing_window",
                        help="Change the window smoothing (def 100bp)",
                        default=100, type=int)
    parser.add_argument("--norm",
                        help="Chose a normalization method",
                        default="scale", choices=['scale', 'log', 'none'])
    parser.add_argument("--mafft_options",
                        help="add extra options to mafft",
                        default="")
    parser.add_argument("--labels",
                        help="Add a legend with the labels of the signals",
                        default=[], nargs='+')
    parser.add_argument("--ext5",
                        help="Extend the 5prime to get more coverage (no align)",
                        default=0, type=int)
    parser.add_argument("--ext3",
                        help="Extend the 3prime to get more coverage (no align)",
                        default=0, type=int)
    parser.add_argument("--force",
                        help="Force to recompute of the MSA plots",
                        default=False, action="store_true")
    parser.add_argument("--thread",
                        help="How many CPU to use for the alignment",
                        default=2, action="store")
    parser.add_argument("--colors",
                        help=("List of color maps for the plots of the "
                              "coverage(s) "
                              "[http://matplotlib.org/examples/color/"
                              "colormaps_reference.html]"),
                        default=[], nargs="+")
    parser.add_argument("--alpha",
                        help="Transparency of the coverage", type=int,
                            default=1)
    parser.add_argument("--no_save_cov",
                        help="Deprecated - does nothing",
                        default=False, action="store_true")
    parser.add_argument("--peaks_threshold",
                        help=("Threshold for extracting the regions under"
                              "peaks as fasta (default 0.65)"),
                        default=0.6, action="store", type=float)
    parser.add_argument("--cons_threshold",
                        help="Threshold for making the consensus (def 0.6)",
                        default=0.6, action="store", type=float)
    parser.add_argument("--no_reorder", 
                        help=("Disable the --reorder of mafft"),
                        default=False, action="store_true")
    parser.add_argument("--cluster", 
                        help=("Cluster the signals based on coverage using "
                        "KMeans"), default=False, action="store_true")
    parser.add_argument("--n_clusters",
                        help="Change the min distance to group clusters",
                        default=0.5, type=int)
    parser.add_argument("--debug",
                        help=("Debug mode print debug messages"),
                        default=False, action="store_true")
    return parser.parse_args()


def get_consensus_ratio(aln_matrix):
    ''' Compute the ratio for each aa in each col '''
    # Get per AA matrix of 0 and 1
    A = (aln_matrix == 1).astype(int)
    C = (aln_matrix == 2).astype(int)
    T = (aln_matrix == 3).astype(int)
    G = (aln_matrix == 4).astype(int)
    TOT = (aln_matrix != 0).astype(float)
    TOT = np.ones(aln_matrix.shape).astype(float)
    # Get the ratio for A
    A_v = np.divide(A.sum(axis=0), TOT.sum(axis=0))
    C_v = np.divide(C.sum(axis=0), TOT.sum(axis=0))
    T_v = np.divide(T.sum(axis=0), TOT.sum(axis=0))
    G_v = np.divide(G.sum(axis=0), TOT.sum(axis=0))
    # Get the final ratio
    A_r = A*A_v
    C_r = C*C_v
    T_r = T*T_v
    G_r = G*G_v
    return A_r + C_r + T_r + G_r


def do_msa(fasta, fname, args):
    if type(fasta) == list:
        logger.info("Multiple fasta found concatenating...")
        call('cat ' + " ".join(fasta) + ' > /tmp/fa4msa.fa', shell=True)
    else:
        logger.info("copying fasta...")
        call('cp -v {} /tmp/fa4msa.fa'.format(fasta), shell=True)
    logger.info("Calling mafft")
    if args.no_reorder:
        order = ""
    else:
        order = "--reorder"

    cmd = ("mafft --thread {p} {order} --auto {extraopt}"
           "/tmp/fa4msa.fa > {align}").format(align=fname, p=args.thread,
                                              extraopt=args.mafft_options, 
                                              order=order)
    call(cmd, shell=True)
    logger.debug(cmd)
    logger.info("MAFFT done")
    return Bio.AlignIO.read(fname, format='fasta')


def main():
    welcome()
    args = get_args()

    # validate some args
    if args.labels != []:
        assert len(args.labels) == len(args.cov)

    if args.debug == True:
        logger.setLevel(logging.DEBUG)
    else:
        logger.setLevel(logging.INFO)
    cov = []
    msafile = args.fa.replace('.fa', '.msa').replace('.fasta', '.msa')
    if '.fasta' or '.fa' in args.fa:
        logger.info("Fasta found,  aligning it...")
        align = True
        if args.force or not os.path.exists(msafile):
            msa = do_msa(args.fa, msafile, args)
        else:
            logger.info("MSA file found, use --force to recompute")
            msa = Bio.AlignIO.read(msafile, format='fasta')
    else:
        msa = Bio.AlignIO.read(args.fa, format='fasta')

    if args.max_seq != 'all':
        msa = msa[:int(args.max_seq)]

    norm = args.norm

    for b in args.cov:
        if '.bam' in b:
            cov.append(coverage.get_bam_cov(b, args.bed, args.ext5, args.ext3))
        if '.bed' in b:
            cov.append(coverage.get_bed_cov(msa, args.bed, b, args.ext5, args.ext3))
            norm = 'none'
        if '.bw' in b or 'bigwig' in b:
            cov.append(coverage.get_bw_cov(b, args.bed, args.ext5, args.ext3))
    if args.title != '':
        title = args.title
    else:
        args.title = os.path.basename(msafile)

    if args.out != 'plotmsa.pdf':
        out = args.out
    else:
        out = os.path.basename(msafile.replace('.msa', '_msaplot.pdf'))

    if args.cov_only:
        plotting.plot_cov_only(msa, out, args, norm, args.cluster, args.n_clusters,
                              cov=cov, ext5=args.ext5, ext3=args.ext3)
    else:
        plotting.plot_msa_cov(msa, out, args, norm, args.cluster, args.n_clusters,
                              cov=cov, ext5=args.ext5, ext3=args.ext3)

    logger.info(f"===\nPlot saved in {args.out} sucessfully!")
    return 0

if __name__ == "__main__":
    main()
