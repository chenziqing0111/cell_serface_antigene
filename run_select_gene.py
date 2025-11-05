# -*- coding: utf-8 -*-
"""
Created on Wed Oct 29 14:11:24 2025

@author: xinyuetang
"""

from select_gene import *

fig, ax = plot_gene_expression(
    csv_file_path='./data/gtex_log2TPM_expression.csv',
    gene='PCSK9',
    fs= (12,8),
    sou = 'GTEx',
    save_path='./result/PCSK9_expression_from_GTEx.png',
)

fig2, ax2 = plot_gene_expression(
    csv_file_path='./data/cellline100_log2TPM_expression.csv',
    gene='PCSK9',
    fs= (14,8),
    sou = 'Cellline',
    save_path='./result/PCSK9_expression_from_celline100.png',  
)
