# plotMSA 

## DEPRECATION WARNING
This readme is deprecated, it was used when c4sciences was aline. You can however still install using setup.py, `pip install .`

## Description
Plots Multiple Sequence Alignment (MSA) with coverage on top of them. The goal of this program is
to discover where factor binds some sequences. Note that with the normalization performed, it's not
possible to compare intensities - it only indicates where on the alignment the factor binds.

## Installation
PlotMSA is availabel on c4science. In order to get your version, you'll need to create an account
on [c4science website](https://c4science.ch/). Hit login, then the blue login button and make an
account.

Once you have an account, the easiest is to setup a password (go to settings, password and set one
up). 

Now you can install the project on your computer: 

If you can, install everything in a virtualenv.

First of, install cython:

```bash 
pip install --user cython
```

If you use password:
```bash 
pip install --user git+https://c4science.ch/diffusion/4106/plotmsa.git
```
If you use ssh key:
```bash 
pip install --user git+ssh://git@c4science.ch/diffusion/4106/plotmsa.git
```

You should be good to go. 

## Usage
You can view the help using this command:

```bash
plotmsa -h
```

Basically, you'll need

* bedfile of the sequences you would like to align
* BAMs/beds/bigWigs of the signal you would like to plot on top (bams recommended)


It's important that the name of the fasta sequence correspond to the coords of the bed file you gave
to the program. Otherwise, it's not possible to relate the sequences to it's position and get the
right signal in the bam file. So in order to get a good fasta, you can use our bed2fasta script
available on [lvgtools](https://lvgtools.epfl.ch/).

Now, you should have a fasta file, containing the features of your bedfile. 

It's best to prealign your fasta using `mafft`. Simply run the command as 

`mafft --auto --reorder yourfile.fa > yourfile.msa`

Plotmsa can do this for you if you provide a fasta to the program, but it's better to align
yourself to have more control and gain time later on. If you have 1000+ sequence, expect this to
take multiple hours. And plotmsa will be very slow also. 

Now, you should have a bedfile, a fasta file, an alignment file and some signals. A basic usage of
plotmsa is as follow (not the usage of  the .msa file and not the .fa):

`plotmsa --bed yourfile.bed --fa yourfile.msa --cov yourfile.bam --out yourmsa.pdf`

Not plotmsa is filtering the alignment by removing the gappy columns. See the `--filter` option.

## I see a lot of warnings !
If you see a lot of warnings, that means the features on your bed are not really covereged by your
signals. It's not a good sign. Plotmsa is design to show you where a factor is binding, and not how
many featurs are bound. So, to have a nice plot, you have to have the majority of your features
bound with signals. Consider first selecting features with signal before running plotmsa.


## Method
Briefly, the signal for each feature is extracted from the signal file and scaled between 0-1
before plotted on top of the alignment. The average of the signals is added on top of the plot.
There are other normalization method available but 99% of the time, you should use scaled. 

The columns of the alignment which are too gappy are removed from the msa before plotting and the
average signals are smoothed using a sliding window.

## Detailed usage
### Output files
The output files consist of a PDF with the plot, and a folder with the consensus found under the
peak (defined by threshold and highlighted on the plot). The plot consists of:

1. At the top. the mean signal. In light grey is the non smoothed version
2. A matrix displaying the alignment with coverage plotted on top. The gap are represented as grey
spots. The aligned region without signal is white and the aligned region with signal are colored
based on the strength of the signal.

### Some noteworthy parameters are:

* --ext5, --ext3
   These allows you to extend the region of the MSA 5prime and 3prime. Useful if your signals are at
the edge of the features you aligned.

* --peaks_threshold
    The threshold to detect peak, between 0-1.

* --cluster
    The signals will be clustered using a kmeans after dim reduction with PCA - see the --n_clusters param to define the number of clusters. 

* --cov_export
  This allows to export the coverage in a text file

* --filter
  The percentage of gap required for a column to be removed   

* --smoothing_window
  The size of the window to smooth the signals.

## Consensus
If, in the aligned input, a feature has the name "consensus" inside, then the latter alignment will
be placed on top with different part in different colors. The naming convention for the consensus is
as follow (here is and example for the HERVH: 

`>HERVH_consensus{5LTR:1-438,pre_gag:904-1254,gag:1255-2852,pro:2908-3267,pol:3268-6371,env:6667-8421,3LTR:8585-9021}`

Each of the subregion will be colored differently with a tag on top of the plot. **No** coverage
should be provided to plotmsa when used in consensus mode. 
