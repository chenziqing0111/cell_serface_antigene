# -*- coding: utf-8 -*-
"""
Created on Wed Oct 29 10:26:50 2025

@author: xinyuetang
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.cm as cm

def create_lollipop_chart(gene, mean_tissue_exprs, custom_colors,fs,sou):
    """
    创建基因表达水平的棒棒糖图
    参数:
    gene: 基因名称
    mean_tissue_exprs: 包含基因表达数据的DataFrame
    custom_colors: 颜色列表
    fs:保存图片尺寸
    sou:图标题中的数据来源（GTEx or Cellline)
    """
    gene_exprs = mean_tissue_exprs[mean_tissue_exprs['gene_symbol'] == gene]
    
    if gene_exprs.empty:
        raise ValueError(f"基因 '{gene}' 在数据中未找到")
    
    gene_exprs = gene_exprs.drop(['gene_symbol', 'gene_id'], axis=1)
    
    plt_data = gene_exprs.T.reset_index()
    plt_data.columns = ['tissue', 'expression']
    plt_data['expression'] = pd.to_numeric(plt_data['expression'])
    
    plt_data = plt_data.sort_values('expression')
    plt_data['tissue'] = pd.Categorical(plt_data['tissue'], categories=plt_data['tissue'], ordered=True)
    

    fig, ax = plt.subplots(figsize=fs)
    
    color_dict = dict(zip(plt_data['tissue'], custom_colors[:len(plt_data)]))
    
    for i, row in plt_data.iterrows():
        ax.plot([row['tissue'], row['tissue']], [0, row['expression']], 
                color=color_dict[row['tissue']], linewidth=1, alpha=0.4)
    
    for i, row in plt_data.iterrows():
        ax.scatter(row['tissue'], row['expression'], 
                  color=color_dict[row['tissue']], s=60, alpha=1)
    
    ax.set_ylim(bottom=0)
    ax.set_title(f'{gene} gene expression levels in tissues from {sou}', 
                 fontsize=16, pad=20)
    ax.set_xlabel('')
    ax.set_ylabel('log2(TPM+1)')
    
    plt.xticks(rotation=85, ha='right')

    ax.grid(False)
    
    ax.spines['bottom'].set_linewidth(0.6)
    ax.spines['left'].set_linewidth(0.6)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    plt.tight_layout()
    
    return fig, ax

def plot_gene_expression(csv_file_path, gene, fs,sou,save_path=None):
    """
    主函数：读取CSV文件并绘制基因表达棒棒糖图
    参数:
    csv_file_path: CSV文件路径
    gene: 基因名称
    fs:保存图片尺寸
    save_path: 图片保存路径（可选）
    """
    try:
        gene_expression = pd.read_csv(csv_file_path)
    except FileNotFoundError:
        raise FileNotFoundError(f"文件 '{csv_file_path}' 未找到")
    
    required_columns = ['gene_symbol', 'gene_id']
    missing_columns = [col for col in required_columns if col not in gene_expression.columns]
    if missing_columns:
        raise ValueError(f"数据中缺少必要的列: {missing_columns}")
    
    n_tissues = len(gene_expression.columns) - 2  # 减去gene_symbol和gene_id
    part_colors = [cm.viridis(i / n_tissues) for i in range(n_tissues)]
    
    fig, ax = create_lollipop_chart(gene, gene_expression, part_colors,fs,sou)
    
    if save_path:
        fig.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"图表已保存至: {save_path}")
    
    plt.show()
    
    return fig, ax

if __name__ == "__main__":

    csv_file = './gtex_log2TPM_expression.csv'
    target_gene = 'PCSK9'
    output_path = f'./{target_gene}_expression_plot.png'  
    
    try:
        fig, ax = plot_gene_expression(csv_file, target_gene, (12,8),save_path=output_path,sou='GTEx')
    except Exception as e:
        print(f"错误: {e}")
        
