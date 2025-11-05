# -*- coding: utf-8 -*-
"""
Created on Fri Oct 31 10:43:07 2025

@author: xinyuetang
"""


from select_cellline import *

fig1, fig2, results = analyze_tissue_specific_genes(
    cellline='A673',
    fc=1,
    top_n=10,
    save_plots=True,
    output_dir='./result/')
