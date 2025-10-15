#!/usr/bin/env python
# -*- coding: utf-8 -*-
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import logging
import sys
from Bio import SeqIO

logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)
ch = logging.StreamHandler(sys.stdout)
logger.addHandler(ch)


def welcome():
    print("""
  _____  ____    _____    __    ____    __  ______  ____    
 |     ||    |  /     \ _|  |_ |    \  /  ||   ___||    \   
 |    _||    |_ |     ||_    _||     \/   | `-.`-. |     \  
 |___|  |______|\_____/  |__|  |__/\__/|__||______||__|\__\ v0.7.3

https://c4science.ch/diffusion/4106/
""")

def make_cmap(rgb, name):
    r, g, b = rgb
    cdict = {'red':  ((0.0, 1, 1),
                      (1, r/255, r/255)),
             'green': ((0.0, 1 , 1),
                       (1, g/255, g/255)),
             'blue':  ((0.0, 1, 1),
                       (1, b/255, b/255)),
             'alpha': ((0.0, 0.0, 0.0),
                       (0.5, 0.0, 0.0),
                       (1.0, 0.8, 0.8))}

    return LinearSegmentedColormap(name, cdict)

def test_cmap(cmap):
    plt.close('all')
    plt.imshow(np.arange(25).reshape(5,5),
               interpolation='none',
               cmap=cmap)
    plt.show()

coldic = {'lightblue':(166,206,227),
          'blue':     (31,120,180),
          'lightgreen':(178,223,138),
          'green':     (51,160,44),
          'lightred': (251,154,153),
          'red':      (227,26,28),
          'lightorange': (253,191,111),
          'orange':    (255,127,0),
          'lightpurple': (202,178,214),
          'purple':   (106,61,154),
          'yellow':   (255,255,153),
          'brown':    (177,89,40)}

for colname,rgb in coldic.items():
    cmap = make_cmap(rgb, colname)
    plt.register_cmap(cmap=cmap)
