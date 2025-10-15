"""
Get coverage module of the plotmsa
"""

import os
import re
from collections import Counter
import pysam
import pyBigWig
import numpy as np
import pandas as pd
from Bio.Align import MultipleSeqAlignment
from Bio.Alphabet import IUPAC, Gapped
from Bio.Align import AlignInfo
from Bio import motifs, AlignIO
from pybedtools import BedTool, chromsizes
from plotmsa.util import *

reg_pos = re.compile('((chr.+):(\d+)-(\d+))')
reg_strand = re.compile('strand=([+-])|\(([+-])\)')


def  get_bed_cov(msa, bed_aln, bed_peaks, ext5=0, ext3=0):
    '''Get the cov from the bedfiles
    '''
    logger.debug('bed_aln: %s', bed_aln)
    logger.debug('bed_peaks: %s', bed_peaks)
    bed_aln = BedTool(bed_aln)
    bed_peaks = BedTool.from_dataframe(BedTool(bed_peaks).to_dataframe().iloc[:, :3])  #ugly as fuck
    feature_w_peaks = bed_aln.intersect(bed_peaks, wa=True, wb=True)
    pf = feature_w_peaks.to_dataframe(names=range(len(str(feature_w_peaks[0]).split('\t'))))
    pf.index = pf.iloc[:, 0].map(str) + ':' + \
               pf.iloc[:, 1].map(str) + '-' + \
               pf.iloc[:, 2].map(str) + '(' + \
               pf.iloc[:, 5].map(str) + ')'
    bed_covs = {}
    notfound = False
    for i, aln in enumerate(msa):
        try:
            peak_positions = pf.loc[aln.name]
        except KeyError:
            notfound = True
            continue
        if len(peak_positions.shape) > 1:
            logger.warning( "Multiple peaks!")
        else:
            peak_positions = pd.DataFrame([peak_positions])  # make it iterable
        d = np.zeros(peak_positions.iloc[:, 2].min() - peak_positions.iloc[:, 1].max() + 1 + ext3 + ext5)
        for _, peak_pos in peak_positions.iterrows():
            if peak_pos.iloc[5] == "+":
                peak_start = peak_pos.iloc[-2] - peak_pos.iloc[1] + ext5
                peak_end = peak_pos.iloc[-1] - peak_pos.iloc[1] + ext5
                assert peak_pos.iloc[-1] - peak_pos.iloc[-2] == peak_end - peak_start
            else:
                peak_start = peak_pos.iloc[2] - peak_pos.iloc[-1] + ext5
                peak_end = peak_pos.iloc[2] - peak_pos.iloc[-2] + ext5
                assert peak_pos.iloc[-1] - peak_pos.iloc[-2] == peak_end - peak_start

            if peak_start < 0:
                peak_start = 0
            if peak_end > peak_pos.iloc[2] + ext3:
                peak_end = peak_pos.iloc[2] + ext3
            d[peak_start:peak_end] = 0.9

            if all(np.isnan(d)):
                logger.error("ERROR: cov is all nan")
            if i < 10:
                logger.debug('Lenght of cov %d', len(d))
                logger.debug('Number of nan in cov: %d', sum(np.isnan(d)))
                logger.debug('Number of nan in cov: %s', np.array_str(d))

            bed_covs[aln.name] = d
        if notfound:
            logger.error("WARNING: some features are not bound!")
    return bed_covs


def get_bam_cov(bamfile, bedfilename, ext5=0, ext3=0):
    """Get the cov signal for bamfiles in each feature. Return an array.
    """
    logger.error(("Computing cov of {bam}...".format(bam=bamfile)))
    logger.info("\t Using bedfile: {bed}...".format(bed=bedfilename))
    logger.info(40*"#")
    with pysam.AlignmentFile(bamfile, 'rb') as samfile, open(bedfilename) as bedfile:
        bed = BedTool(bedfile)
        bed.set_chromsized = 'hg19'
        chrom_len = chromsizes('hg19')
        data = {}
        # for b in islice(bed, 100):
        for x, b in enumerate(bed):
            if x % 1000 == 0 and x != 0:
                logger.info(str(x) + ' entries processed...')
            if 'gl' in b.chrom or 'ap' in b.chrom:  # skip weird chr
                logger.info('Skipped weird chromosome {}'.format(b.chrom))
                continue
            if b.strand == "+":
                rec_array = samfile.pileup(str(b.chrom), b.start-ext5, b.end + 1 + ext3, truncate=True)
                rec_array = {a.pos: a.n for a in rec_array}
                d = [rec_array[i] if i in rec_array.keys() else 0 for i in range(b.start-ext5, b.end+1+ext3) ]
            elif b.strand == "-":
                rec_array = samfile.pileup(str(b.chrom), b.start-ext3, b.end + 1 + ext5, truncate=True)
                rec_array = {a.pos: a.n for a in rec_array}
                d = [rec_array[i] if i in rec_array.keys() else 0 for i in range(b.start-ext3, b.end+1+ext5) ]
                d = d[::-1]
            # if d.sum() == 0:
                # logger.info('Sequence with no signal removed {}:{}-{}'.format(b.chrom, b.start, b.end))
            bed_elem = b.chrom + ':' +  str(b.start) + '-' +  str(b.end) + "({})".format(str(b.strand))
            data[bed_elem] = d
    logger.info("Sequence remaining: {}/{}".format(len(data), x))
    logger.info("Done...")
    return data


def get_bw_cov(bwfilename, bedfilename, ext5=0, ext3=0):
    logger.info("Computing cov of {bw}...".format(bw=bwfilename))
    logger.info("\t Using bedfile: {bed}...".format(bed=bedfilename))
    data = {}
    with open(bedfilename) as bedfile:
        bw = pyBigWig.open(bwfilename)
        bed = BedTool(bedfile)
        data = {}
        for x, b in enumerate(bed):
            if x % 1000 == 0 and x != 0:
                logger.info(str(x) + ' entry processed...')
            if 'gl' in b.chrom or 'ap' in b.chrom:  # skip weird chr
                logger.info('Skipped weird chromosome {}'.format(b.chrom))
                continue
            try:
                if b.strand == "+":
                    d = np.array(bw.values(str(b.chrom), int(b.start - ext5), int(b.end + ext3)))
                elif b.strand == "-":
                    d = np.array(bw.values(str(b.chrom), int(b.start - ext3), int(b.end + ext5)))
            except RuntimeError:
                logger.warning("pybw thinks this is invalid: (remmeber ext)")
                logger.warning(str(b.chrom), int(b.start), int(b.end))
                d = np.array([np.nan])
            if np.nansum(d) > 0:
                d[np.isnan(d)] = 0
                if b.strand == '-':
                    d = d[::-1]
                bed_elem = (str(b.chrom) + ':'
                +  str(b.start) + '-' +  str(b.end)
                + "({})".format(str(b.strand)))
                data[bed_elem] = d
            else:
                logger.debug(("Coverage not found or too "
                             "low for {c}:{s}-{e} ...").format(c=b.chrom,
                                                               s=b.start,
                                                               e=b.end))
    logger.info("Sequence remaining: {}/{}".format(len(data), x))
    logger.info("Done...")
    bw.close()
    return data


def base2int(base):
    ''' Convert a base (a,c,t,g) to (1,2,3,4). The rest goes to 0 (n,-) -> (0)'''
    base = base.upper()
    if base == 'A':
        return 1
    elif base == 'C':
        return 2
    elif base == 'T':
        return 3
    elif base == 'G':
        return 4
    elif base == 'X':
        return 0
    return np.nan


def int2base(integer):
    '''Reverse mapping of the base2int'''
    if integer == 1:
        return 'A'
    elif integer == 2:
        return 'C'
    elif integer == 3:
        return 'T'
    elif integer == 4:
        return 'G'
    elif integer == 0:
        return 'X'
    return "-"


def seq2int(seq):
    ''' Convert a seqence into int using the base2int function'''
    return [base2int(aa) for aa in seq.seq]


def myslice(ext5, ext3):
    """ Slice the row with ext5 and ext3"""
    if ext3 == 0:
        return slice(ext5, None)
    return slice(ext5, -ext3)


def build_matrix_cov(msa, cov, norm, ext5=0, ext3=0):
    """Construct the coverage matrix"""
    max_len = 0
    for aln in msa:
        if len(aln) > max_len:
            max_len = len(aln)

    aln_matrix = np.empty((len(msa), max_len + ext5 + ext3))

    cons = None
    logger.debug('max length %d', max_len)
    regions = None
    index = []
    sl = myslice(ext5, ext3)
    for i, rec in enumerate(msa):
        index.append(rec.name)
        if cov is None:
            aln_matrix[i, sl] = seq2int(rec)
            if 'consensus' in rec.name:   # set consensus to nan
                logger.info('Consensus found!')
                cons_regex = re.compile('(\w+):(\d+)-(\d+)')
                regions = cons_regex.findall(rec.name)
                cons = np.array([base2int(b) for b in rec])
                aln_matrix[i, ~np.isnan(aln_matrix[i, sl])] = 4  #4 is darkgrey
        else:
            rec_cov = anotate_cov(rec, cov, ext5, ext3)
            if norm == 'scale':
                aln_matrix[i, :] = ((rec_cov - np.nanmin(rec_cov))
                                    / (np.nanmax(rec_cov) - np.nanmin(rec_cov)))
            elif norm == 'log':
                aln_matrix[i, :] = np.log(rec_cov)
            elif norm == 'none':
                aln_matrix[i, :] = rec_cov
            else:
                raise NameError("Wrong normlization method")
    aln_matrix[aln_matrix < 0.05] = 0
    return aln_matrix, cons, regions, np.array(index)


def anotate_cov(rec, cov, ext5=0, ext3=0):
    """Transform the coverage to map on the MSA"""
    icount = 0
    new_data = np.zeros(len(rec) + ext5 + ext3)
    if 'consensus' in rec.name:
        rec_cov = np.ones(len(rec))
    else:
        try:
            try:
                match = reg_pos.search(rec.description).groups(0)
                allmatch, chrom, start, end = match
            except:
                logger.error(("ERROR: could not match the regexp to the name "
                             "%s of the fasta " "description - exiting..."),
                             rec.description)
                sys.exit(1)

            start = str(int(start))
            strand = reg_strand.search(rec.description).group(0)
            keyname = "{chrom}:{start}-{end}{strand}".format(start=start,
                                                             end=end,
                                                             chrom=chrom,
                                                             strand=strand)
            rec_cov = cov[keyname]
        except KeyError:
            logger.warning("Warning: No cov found on {}".format(keyname, rec.description))
            rec_cov = np.tile(np.nan, len(rec) + ext3 + ext5)


    for i in range(len(new_data)):
        try:
            if i < ext5:
                new_data[i] = rec_cov[icount]
                icount += 1
            elif ext5 <= i < (len(rec) + ext5):
                base = rec[i-ext5]
                if base == '-':
                    new_data[i] = np.nan
                else:
                    new_data[i] = rec_cov[icount]
                    icount += 1
            elif (len(rec) + ext5) <= i < (len(rec) + ext3 + ext5):
                new_data[i] = rec_cov[icount]
                icount += 1
        except IndexError:
            raise IndexError(("Fatal error: discrepancy between msa, bed and cov. "
                              "Ensure you use the MSA generaged from the bed you input"))
    return new_data


def conservation_ratio(aln_matrix):
    ''' Given a aln matrix, compute the conservation ratio for each colums
        return an array of len = number of columns in matrix'''
    length = aln_matrix.shape[0]
    conservation = []
    for col in aln_matrix.T:
        counts = Counter(col)
        most_common = counts.most_common()
        consensus_base = most_common[0][0]
        consensus_count = most_common[0][1]
        if consensus_base == 0:
            consensus_base = most_common[1][0]
            consensus_count = most_common[1][1]
        conservation.append(consensus_count / float(length))
    return conservation


def get_regions_pos(cons, regions):
    regions_sig = np.tile(np.nan, len(cons))
    regions_df = pd.DataFrame(regions)
    regions_df.columns = ['name', 'start', 'stop']
    regions_df.start = regions_df.start.apply(int)
    regions_df.stop = regions_df.stop.apply(int)
    icount = 1
    prev_pos = -1
    for j, base in enumerate(cons):
        if not np.isnan(base):
            w = (icount >= regions_df.start) & (icount <= regions_df.stop)
            if w.any():
                pos = np.where(w)[0][0]
                regions_sig[j] =  pos + 5
                if pos != prev_pos:
                    regions_df.ix[pos, 'start_offset'] = j
                    prev_pos = pos
            icount += 1
    logger.info(set(regions_sig[~np.isnan(regions_sig)]))
    regions_df['length'] = regions_df['stop'] - regions_df['start']
    return regions_sig, regions_df


def get_under_peak_seq(aln_matrix_base, where, lab, fileout, threshold, index,
                       outfolder):
    if not os.path.exists(outfolder):
        os.mkdir(outfolder)
    if sum(where) == 0:
        logger.warning("No peak detected, try lowering the threshold")
        fileout.write('>cov {} under peak cons\n'.format(lab))
        fileout.write('No peaks\n')
    else:
        sliced = aln_matrix_base[:, where]
        align = MultipleSeqAlignment([], Gapped(IUPAC.ambiguous_dna, "N"))
        for counter, x in enumerate(sliced):
            seq = "".join([int2base(i) for i in x])
            align.add_sequence(index[counter], seq)
        if lab == 'Full MSA':
            AlignIO.write(align, open(outfolder + '/fullmsa.msa', 'w'), 'fasta')
        else:
            fname = outfolder + '/' + lab + '.msa'
            AlignIO.write(align, open(fname, 'w'), 'fasta')
            peak_pos = np.where(where)[0]
            peak_start = peak_pos[(peak_pos - np.roll(peak_pos, 1)) != 1]
            peak_end = peak_pos[(peak_pos - np.roll(peak_pos, -1)) != -1]
            peaks_se = ['({},{})'.format(i,j) for i,j in zip(peak_start,
                                                             peak_end)]
            cons = AlignInfo.SummaryInfo(align).dumb_consensus(threshold=threshold)
            fileout.write(('>cov {} under peak cons '
                           'pos:{}\n').format(lab, "|".join(peaks_se)))
            fileout.write(str(cons)+'\n')
