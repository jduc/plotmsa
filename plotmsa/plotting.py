"""
Plotting module of the plotmsa script
"""

import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib import gridspec, colors
import matplotlib.patches as mpatches
from matplotlib import pyplot as plt
from scipy import signal
from plotmsa import coverage
from sklearn.cluster import KMeans, DBSCAN
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from plotmsa.util import *

plt.rcParams.update({"font.size": 10})


def truncate_colormap(cmap, minval=0.0, maxval=1.0, n=100):
    new_cmap = colors.LinearSegmentedColormap.from_list(
        'trunc({n},{a:.2f},{b:.2f})'.format(n=cmap.name, a=minval, b=maxval),
        cmap(np.linspace(minval, maxval, n)))
    return new_cmap


def plot_msa_cov(msa, outname, args, norm, cluster, n_clusters, cov=[],
                 ext5=0, ext3=0):
    '''Do the MSA plot with the coverage of a chipseq'''
    window = np.ones(args.smoothing_window)/float(args.smoothing_window)
    # Get the base alingment
    aln_matrix_base, cons, regions, index = coverage.build_matrix_cov(msa, None, 'none',
                                                               ext5, ext3)
    n_elem = aln_matrix_base.shape[0] if cons is None else aln_matrix_base.shape[0] - 1
    if args.filter > 0:
        aln_matrix_base, not_too_gapped = clean_aln_matrix(aln_matrix_base,
                                                           perc_gap=args.filter)

    # plot the conservation if cons there is no coverage 
    if cov == []:
        plt.close('all')
        fig = plt.figure(figsize=(8,5))
        gs = gridspec.GridSpec(2, 1, height_ratios=[1, 5])
        ax1 = plt.subplot(gs[0])
        ax2 = plt.subplot(gs[1], sharex=ax1)
        aln_matrix_copy = np.empty(aln_matrix_base.shape)
        aln_matrix_copy.fill(np.nan)
        conservation = coverage.conservation_ratio(aln_matrix_base)
        conservation_smooth = signal.convolve(conservation, window, mode='same')
        ax1.plot(conservation_smooth, color='#000000', alpha=0.5, lw=1)
        ax1.set_ylabel('conservation')
        # aln_matrix_copy[0, :], regions_df =  coverage.get_regions_pos(cons,
        #                                                               regions)
        # aln_matrix_base[0, :] = np.nan
        # col = ['purple', 'orange', 'red', 'y', 'blue', 'green', 'c']
        # mycm2 = ListedColormap(col)
        # for (row, c) in zip(regions_df.iterrows(), col):
        #     x_start = row[1]['start_offset']
        #     length = row[1]['length']
        #     name = row[1]['name']
        #     ax2.annotate(name, xy=(x_start + length/3, -.5), fontsize=10, color=c, 
        #                  va='bottom')
        mycm = ListedColormap(['firebrick', 'forestgreen', 'darkblue', 'gold'])
        ax2.imshow(aln_matrix_base, interpolation='none', aspect='auto',
                   cmap=mycm, alpha=1)
        # ax2.imshow(aln_matrix_copy, interpolation='none', aspect='auto',
        #            cmap=mycm2, alpha=1)
    else:
        if cluster:
            aln_matrix_cluster = np.zeros(aln_matrix_base.shape)
            for ncov, c in enumerate(cov):
                logger.info('Getting cov # {} for cluster'.format(ncov+1))
                aln_matrix, cons, regions, index = coverage.build_matrix_cov(msa, c,
                                                                      norm=norm, ext5=ext5,
                                                                      ext3=ext3)
                if args.filter > 0:
                    aln_matrix = aln_matrix[:, not_too_gapped]
                aln_matrix_cluster += aln_matrix

            X = StandardScaler().fit_transform(np.nan_to_num(aln_matrix_cluster, 0))
            pca = PCA(n_components=200).fit(X)
            X_red = pca.transform(X)
            logger.info("Starting clustering...")
            clusters = KMeans(n_clusters=n_clusters).fit_predict(X_red)
            logger.info("Data assigned to {} clusters...".format(len(set(clusters))))
            o = np.argsort(-clusters)
            aln_matrix_base = aln_matrix_base[o, :]
            index = index[0]

        if regions is not None:
            plt.close('all')
            fig = plt.figure(figsize=(16,10))
            gs = gridspec.GridSpec(3, 1, height_ratios=[1, 0.1, 5])
            ax1 = plt.subplot(gs[0])
            ax2 = plt.subplot(gs[2], sharex=ax1)
            ax3 = plt.subplot(gs[1], sharex=ax1)
            ax3.axis('off')
            regions_sig, regions_df =  coverage.get_regions_pos(cons, regions)
            col = ['purple', 'orange', 'red', 'y', 'blue', 'green', 'c']
            mycm2 = ListedColormap(col)
            for (row, c) in zip(regions_df.iterrows(), col):
                x_start = row[1]['start_offset']
                length = row[1]['length']
                name = row[1]['name']
                ax3.add_patch(mpatches.Rectangle(xy=(0, 0), width=2000, 
                                                 height=1, color=c))
                ax3.text(s=name, x=(x_start+length)/2, y=0.5, fontsize=2,
                         color='k', va='center', ha='center')
                print(x_start)
                print(length)
                print(regions_sig)
                ax3.set_ylim((0,1))
        else:
            plt.close('all')
            fig = plt.figure(figsize=(16,10))
            gs = gridspec.GridSpec(2, 1, height_ratios=[1, 5])
            ax1 = plt.subplot(gs[0])
            ax2 = plt.subplot(gs[1], sharex=ax1)

        mycm = ListedColormap(['white', 'white', 'white', 'white'])
        ax2.imshow(aln_matrix_base, interpolation='none', aspect='auto',
                   cmap=mycm, alpha=1)
    # Add the coverage on top
    if args.colors==[]:
        colors = ['purple', 'red', 'blue', 'green', 'orange', 'brown', 
                  'lightpurple', 'lightred', 'lightgreen', 'lightorange',
                  'lightred', 'yellow', 'Greys']
    else:
        colors = args.colors

    # Export the full msa plot
    with open(outname.replace('.pdf', '_cons.fa'), 'w') as fileout:
        coverage.get_under_peak_seq(aln_matrix_base,
                                    np.ones(aln_matrix_base.shape[1],
                                            dtype=bool), 'Full MSA', fileout,
                                    args.cons_threshold, index,
                                    outname.replace('.pdf', '_underpeaks'))

    handles = []
    with open(outname.replace('.pdf', '_peak_cons.fa'), 'w') as fileout:
        for ncov, c in enumerate(cov):
            logger.info('Plotting cov # {}'.format(ncov+1))
            aln_matrix, cons, regions, index = coverage.build_matrix_cov(msa, c,
                                                                  norm=norm, ext5=ext5,
                                                                  ext3=ext3)
            if cluster:
                aln_matrix = aln_matrix[o]
                index = index[o]
            if args.filter > 0:
                aln_matrix = aln_matrix[:, not_too_gapped]
            if args.labels == []:
                lab = str(ncov)
            else:
                lab = args.labels[ncov]
            accumulation = np.nanmean((aln_matrix), axis=0)
            acc_s = np.nan_to_num(accumulation)
            accumulation_smooth = signal.convolve(acc_s, window, mode='same')
            if args.cov_export:
                np.savetxt(outname.replace(".pdf", f"_{lab}.txt"), accumulation_smooth)
            underpeak = accumulation_smooth > float(args.peaks_threshold)
            coverage.get_under_peak_seq(aln_matrix_base, underpeak, lab,
                                        fileout, args.cons_threshold, index,
                                        outname.replace('.pdf', '_underpeaks'))
            mask = np.ma.masked_where(aln_matrix == 0, aln_matrix)
            # Plotting
            cmap = plt.get_cmap(colors[ncov])
            cmap._init()
            topcol = cmap(0.99)
            ax1.plot(accumulation, 'grey', lw=0.5, alpha=0.4)
            ax1.plot(accumulation_smooth, color=topcol, lw=1, alpha=0.8)
            ax1.fill_between(range(len(accumulation_smooth)),
                             0,
                             accumulation_smooth,
                             where=underpeak,
                             color=topcol, alpha=0.2, lw=0)
            handles.append(mpatches.Patch(color=topcol, label=lab))
            ax2.imshow(mask, interpolation='none', aspect='auto', cmap=cmap,
                       alpha=args.alpha, vmin=0, vmax=1)

    # axis configuration 
    ax1.xaxis.set_visible(False)
    ax1.grid('off')
    ax1.set_title(args.title + ' (n={})'.format(n_elem))
    ax1.patch.set_facecolor('white')
    if norm == 'scale':
        ax1.set_ylim(0,1)
        ax1.set_yticks([0,1])
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['bottom'].set_visible(False)
    ax1.spines['left'].set_position(('axes', -0.01))
    if args.labels != []:
        ax2.legend(handles=handles, bbox_to_anchor=(1.005, 1), loc=2,
                   borderaxespad=0)
    # Shade the ext
    if ext5 > 0:
        ext_mat = np.zeros((aln_matrix.shape))
        ext_mat[:, 0:ext5] = 1
        ax2.imshow(ext_mat, cmap="Greys", alpha=0.05, aspect='auto', interpolation='none', vmin=0,
                   vmax=1)
    if ext3 > 0:
        ext_mat = np.zeros((aln_matrix.shape))
        ext_mat[:, (aln_matrix.shape[1] - ext3):] = 1
        ax2.imshow(ext_mat, cmap="Greys", alpha=0.05, aspect='auto', interpolation='none', vmin=0,
                   vmax=1)
    ax2.grid(False)
    ax2.yaxis.set_visible(False)
    ax2.xaxis.set_visible(True)
    ax2.set_ylabel('[bp]')
    ax2.patch.set_facecolor('#DADADA')
    ax2.spines['left'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.spines['top'].set_visible(False)
    ax2.spines['bottom'].set_position(('axes', -0.05))
    ax2.set_xlim(0, aln_matrix_base.shape[1])

    plt.subplots_adjust(hspace=0.05, wspace=0, left=0.06, right=0.80)
    plt.savefig(outname)
    plt.close()


def plot_cov_only(msa, outname, args, norm, cluster, n_clusters, cov=[],
                 ext5=0, ext3=0):
    window = np.ones(args.smoothing_window)/float(args.smoothing_window)
    # Get the base alingment
    aln_matrix_base, cons, regions, index = coverage.build_matrix_cov(msa, None, 'none',
                                                               ext5, ext3)
    n_elem = aln_matrix_base.shape[0] if cons is None else aln_matrix_base.shape[0] - 1
    if args.filter > 0:
        aln_matrix_base, not_too_gapped = clean_aln_matrix(aln_matrix_base,
                                                           perc_gap=args.filter)
    conservation = coverage.conservation_ratio(aln_matrix_base)
    conservation_smooth = signal.convolve(conservation, window, mode='same')
    if args.cov_export:
        np.savetxt(outname.replace(".pdf", f"_cons.txt"), conservation_smooth)

    # Add the coverage on top
    if args.colors==[]:
        colors = ['purple', 'red', 'blue', 'green', 'orange', 'brown', 
                  'lightpurple', 'lightred', 'lightgreen', 'lightorange',
                  'lightred', 'yellow', 'Greys']
    else:
        colors = args.colors

    plt.close('all')
    fig = plt.figure(figsize=(16,10))
    gs = gridspec.GridSpec(2, 1, height_ratios=[1, 1])
    ax1 = plt.subplot(gs[0])
    ax2 = plt.subplot(gs[1], sharex=ax1)
    handles = []
    for ncov, c in enumerate(cov):
        logger.info('Plotting cov # {}'.format(ncov+1))
        aln_matrix, cons, regions, index = coverage.build_matrix_cov(msa, c,
                                                              norm=norm, ext5=ext5,
                                                              ext3=ext3)
        if args.filter > 0:
            aln_matrix = aln_matrix[:, not_too_gapped]
        if args.labels == []:
            lab = str(ncov)
        else:
            lab = args.labels[ncov]
        accumulation = np.nanmean((aln_matrix), axis=0)
        acc_s = np.nan_to_num(accumulation)
        accumulation_smooth = signal.convolve(acc_s, window, mode='same')
        if args.cov_export:
            np.savetxt(outname.replace(".pdf", f"_{lab}.txt"), accumulation_smooth)
        underpeak = accumulation_smooth > float(args.peaks_threshold)
        with open(outname.replace('.pdf', '_cons.fa'), 'w') as fileout:
            coverage.get_under_peak_seq(aln_matrix_base, underpeak, lab,
                                        fileout, args.cons_threshold, index,
                                        outname.replace('.pdf', '_underpeaks'))
        # Plotting
        cmap = plt.get_cmap(colors[ncov])
        cmap._init()
        topcol = cmap(0.99)
        ax1.plot(accumulation, 'grey', lw=0.5, alpha=0.4)
        ax1.plot(accumulation_smooth, color=topcol, lw=1.5, alpha=0.8)
        ax1.fill_between(range(len(accumulation_smooth)),
                         0,
                         accumulation_smooth,
                         where=underpeak,
                         color=topcol, alpha=0.2, lw=0)
        handles.append(mpatches.Patch(color=topcol, label=lab))

    # axis configuration 
    ax1.xaxis.set_visible(False)
    ax1.grid('off')
    ax1.set_title(args.title + ' (n={})'.format(n_elem))
    ax1.patch.set_facecolor('white')
    if norm == 'scale':
        ax1.set_ylim(0,1)
        ax1.set_yticks([0,1])
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['bottom'].set_visible(False)
    ax1.spines['left'].set_position(('axes', -0.01))
    if args.labels != []:
        ax1.legend(handles=handles, bbox_to_anchor=(1.005, 1), loc=2,
                   borderaxespad=0)
    ax2.plot(conservation, 'grey', lw=0.5, alpha=0.4)
    ax2.plot(conservation_smooth, color='#000000', alpha=1, lw=1.5)
    ax2.set_ylabel('conservation %')
    ax2.grid(False)
    ax2.set_ylim(0,1)
    ax2.spines['right'].set_visible(False)
    ax2.spines['top'].set_visible(False)
    ax2.spines['bottom'].set_position(('axes', -0.05))
    ax2.spines['left'].set_position(('axes', -0.01))
    plt.subplots_adjust(hspace=0.05, wspace=0, left=0.06, right=0.80)
    plt.savefig(outname)
    print(f"saved as {outname}")
    plt.close()


def clean_aln_matrix(aln_matrix, perc_gap=0):
    '''Remove the rows full of np.nan and the clumns with a lot of gaps. A lot means only perc_gap
    don't have gaps'''
    aln_matrix_c = aln_matrix[~(np.isnan(aln_matrix).all(axis=1))]
    n_gaps = (np.isnan(aln_matrix_c)).sum(axis=0)
    n_seqs = aln_matrix_c.shape[0] - n_gaps
    shitty_columns = (n_gaps / (n_seqs + n_gaps) >= perc_gap)
    logger.info('Cleaning matrix, removed: {} columns'.format(sum(shitty_columns)))
    # seq_to_remove = ((~np.isnan(aln_matrix_c[:, shitty_columns]))).any(axis=1)
    # aln_matrix_c = aln_matrix_c[~seq_to_remove, :]
    aln_matrix_c = aln_matrix_c[:, ~shitty_columns]
    # to developp...
    return aln_matrix_c, ~shitty_columns
