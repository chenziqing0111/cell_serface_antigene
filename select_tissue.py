# -*- coding: utf-8 -*-
"""
Created on Wed Oct 29 10:36:28 2025

@author: xinyuetang
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

def create_boxplot(plt_data, custom_colors, n, tissue_name):
    """
    参数:
    plt_data: 绘图数据
    custom_colors: 颜色字典
    n: 基因数量
    tissue_name: 组织名称
    """
    fig, ax = plt.subplots(figsize=(12, 8))
    
    sns.boxplot(data=plt_data, x='Tissue', y='Expression', 
                ax=ax, showfliers=False, color='lightgray')
    
    sns.stripplot(data=plt_data, x='Tissue', y='Expression', 
                  hue='gene_symbol', palette=custom_colors,
                  jitter=0.15, size=4, ax=ax)

    ax.set_title(f'Top {n} genes highly expressed in {tissue_name} tissues', fontsize=16)
    ax.set_xlabel('')
    ax.set_ylabel('log2(TPM+1)')
    plt.xticks(rotation=70, ha='right')
    
    xtick_labels = ax.get_xticklabels()
    for label in xtick_labels:
        if label.get_text() == tissue_name:
                label.set_color('green')  # 设置为绿色
                label.set_fontweight('bold')  # 加粗增强突出效果
                label.set_fontsize(10)  # 可选：增大字体
    ax.legend(title='Gene', bbox_to_anchor=(1.05, 1), loc='upper left')
    
    ax.grid(False)
    plt.tight_layout()
    return fig, ax

def create_scatter_plot(tissue_tau_exprs, tissue_name):
    """
    参数:
    tissue_tau_exprs: 包含tau_score, Expression, gene_symbol的数据框
    tissue_name: 组织名称
    """
    fig, ax = plt.subplots(figsize=(10, 8))
    
    colors = ['darkred' if tau > 0.8 else 'darkgreen' 
              for tau in tissue_tau_exprs['tau_score']]
    
    ax.scatter(tissue_tau_exprs['tau_score'], tissue_tau_exprs['Expression'],
               c=colors, alpha=0.8, s=50)
    
    high_tau = tissue_tau_exprs[tissue_tau_exprs['tau_score'] > 0.8]
    for _, row in high_tau.iterrows():
        ax.annotate(row['gene_symbol'], 
                   (row['tau_score'], row['Expression']),
                   xytext=(5, 5), textcoords='offset points',
                   fontsize=8, color='darkred')
    
    ax.set_xlim(0, tissue_tau_exprs['tau_score'].max() * 1.05)
    ax.set_ylim(0, tissue_tau_exprs['Expression'].max() * 1.05)
    ax.set_xlabel('Tau Index (Tissue Specificity)')
    ax.set_ylabel('log2(TPM+1)')
    ax.set_title(f'Relationship Between Tau Index and {tissue_name} Expression')
    
    ax.axvline(x=0.8, color='gray', linestyle='--', alpha=0.7)
    
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='darkred', label='High Tau (>0.8)'),
        Patch(facecolor='darkgreen', label='Low Tau (≤0.8)')
    ]
    ax.legend(handles=legend_elements, loc='upper left')
    
    plt.tight_layout()
    return fig, ax

def filter_tissue_specific_genes(tissue, fc=2, data_dir='./data/gtex_tissue_expr_diff_bypart/'):
    """
    参数:
    tissue: 组织名称
    fc: 差异倍数阈值
    data_dir: 数据目录
    """
    all_result_df = pd.read_csv(f'{data_dir}/{tissue}_other_tissues_diff_ttest.csv')
    gtex_tau_score = pd.read_csv('./data/gtex_gene_Tau_score.csv')
    ensem_pro_ref = pd.read_csv('./data/EnsemID_Protein_ref.csv')
    
    index_col = f'{tissue}_mean'
    q75 = all_result_df[index_col].quantile(0.75)
    
    #condition1
    condition1 = all_result_df[index_col] > q75
    #condition2
    diff_cols = [col for col in all_result_df.columns if 'Diff' in col]
    condition2 = (all_result_df[diff_cols] > fc).all(axis=1)
    
    tissue_enrich_df = all_result_df[condition1 & condition2]
    
    tissue_enrich_tau_df = pd.merge(
        tissue_enrich_df, 
        gtex_tau_score, 
        left_on='Name', 
        right_on='gene_id', 
        how='left')
    
    cols = ['tau_score', 'gene_symbol', 'Name'] + [col for col in tissue_enrich_tau_df.columns 
                                                  if col not in ['tau_score', 'gene_symbol', 'Name']]
    tissue_enrich_tau_df = tissue_enrich_tau_df[cols].sort_values('tau_score', ascending=False)
   
    #select membrane protein
    mem_pro_gene = ensem_pro_ref[['From','Protein.names','Entry', 'Protein.families','if_memabrane_Pro', 'is_cspa_memabranePro']].query("if_memabrane_Pro == 'yes' or is_cspa_memabranePro == 'yes'")
    tissue_enrich_mempro_tau_df = tissue_enrich_tau_df[tissue_enrich_tau_df['Name'].isin(mem_pro_gene['From'])]
    tissue_enrich_mempro_tau_df = pd.merge(tissue_enrich_mempro_tau_df, mem_pro_gene,left_on='Name',right_on='From',how='left')

    return tissue_enrich_mempro_tau_df

def analyze_tissue_specific_genes(tissue, fc=2, data_dir='./data/gtex_tissue_expr_diff_bypart/', 
                                 top_n=10, save_plots=False, output_dir='./result/'):
    """
    参数:
    tissue: 组织名称
    fc: 差异倍数阈值
    data_dir: 数据目录
    top_n: 显示前N个基因
    save_plots: 是否保存图片
    output_dir: 输出目录
    """

    tissue_enrich_tau_df = filter_tissue_specific_genes(tissue, fc, data_dir)
    
    mempro_enrich_gene = tissue_enrich_tau_df[['tau_score','gene_symbol', 'Name', 'Protein.names','Entry', 'Protein.families','if_memabrane_Pro', 'is_cspa_memabranePro']]
    mempro_enrich_gene.rename(columns={mempro_enrich_gene.columns[2]: 'ensemble_id'}, inplace=True)

    if tissue_enrich_tau_df.empty:
        print(f"在组织 {tissue} 中没有找到满足条件的特异性基因")
        return None, None, tissue_enrich_tau_df
    
    print(f"在组织 {tissue} 中找到 {len(tissue_enrich_tau_df)} 个特异性膜蛋白基因")
    
    csv_filename = f'{output_dir}/{tissue}_tissue_specific_membrane_protein_genes.csv'
    mempro_enrich_gene.to_csv(csv_filename, index=False)

    top_genes = tissue_enrich_tau_df.head(top_n)
    mean_cols = [col for col in top_genes.columns if 'mean' in col]
    tissue_enrich_exprs = top_genes[['gene_symbol'] + mean_cols]
    
    genes = tissue_enrich_exprs['gene_symbol'].tolist()
    
    colors = sns.color_palette("Paired", len(genes))
    custom_colors = dict(zip(genes, colors))
    
    plt_data = tissue_enrich_exprs.melt(
        id_vars=['gene_symbol'],
        var_name='Tissue',
        value_name='Expression'
    )
    plt_data['Tissue'] = plt_data['Tissue'].str.replace('_mean', '', regex=False) 
    
    fig1, ax1 = create_boxplot(plt_data, custom_colors, len(genes), tissue)
    
    index_col = f'{tissue}_mean'
    sel_tissue_tau_exp = tissue_enrich_tau_df[['gene_symbol', 'tau_score', index_col]].copy()
    sel_tissue_tau_exp.columns = ['gene_symbol', 'tau_score', 'Expression']
    
    fig2, ax2 = create_scatter_plot(sel_tissue_tau_exp, tissue)
    
    if save_plots:
        fig1.savefig(f'{output_dir}/{tissue}_boxplot.png', dpi=300, bbox_inches='tight')
        fig2.savefig(f'{output_dir}/{tissue}_scatter.png', dpi=300, bbox_inches='tight')
        print(f"图表已保存至 {output_dir}")

    plt.show()
    
    return fig1, fig2, tissue_enrich_tau_df

if __name__ == "__main__":

    tissue = 'Adipose-Subcutaneous'  # 可以更改为任何组织名称
    fc = 2  # 差异倍数阈值
    
    fig1, fig2, result_df = analyze_tissue_specific_genes(
        tissue=tissue, 
        fc=fc,
        top_n=10,
        save_plots=True,
        output_dir='./results/'
    )
  
    if result_df is not None and not result_df.empty:
        print(f"\n在 {tissue} 中特异性表达的前10个基因:")
        print(result_df[['gene_symbol', 'tau_score', f'{tissue}_mean']].head())
        

