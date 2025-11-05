# -*- coding: utf-8 -*-
"""
Created on Wed Oct 29 11:11:10 2025

@author: xinyuetang
"""

from select_tissue import *

fig1, fig2, results = analyze_tissue_specific_genes(
    #tissue='Adipose-Subcutaneous',
    tissue = 'Liver',
    fc=2,
    top_n=10,
    save_plots=True,
    output_dir='./result/')
