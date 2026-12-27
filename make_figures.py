from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

root = Path(__file__).resolve().parent
out = root/'figures'; out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.titlesize':14,
                     'axes.labelsize':12,'xtick.labelsize':11,'ytick.labelsize':11,
                     'savefig.facecolor':'white','axes.spines.top':False,'axes.spines.right':False})
importance = pd.read_csv(root/'screening_outputs'/'verified_binary_RF_importance.csv').rename(columns={'normalized_gini_percent':'percent'})
labels={'band4':'Band 4','NBR':'NBR','B54':'B5/B4','TCG':'TCG','DEM':'DEM',
        'AnomB54':'B5/B4 anomaly','DiffB54':'B5/B4 difference'}
fig,axes=plt.subplots(1,2,figsize=(8.4,4.7),sharex=True)
for ax,year,color in zip(axes,[2005,2009],['#326795','#397466']):
    d=importance.loc[importance.year.eq(year)].sort_values('percent')
    ax.barh([labels[x] for x in d.predictor],d.percent,color=color,height=.66)
    for i,v in enumerate(d.percent):ax.text(v+.65,i,f'{v:.1f}',va='center',fontsize=11)
    ax.set_title(f'{year} binary RF',pad=12)
    ax.set_xlim(0,54);ax.set_xticks([0,10,20,30,40,50]);ax.grid(axis='x',color='#dddddd',lw=.55)
    ax.set_axisbelow(True);ax.tick_params(axis='y',length=0)
fig.supxlabel('Normalized mean decrease in Gini (%)',fontsize=12,y=.035)
fig.subplots_adjust(left=.17,right=.99,bottom=.17,top=.89,wspace=.95)
fig.savefig(out/'figure7_binary_RF_importance.png',dpi=350)
plt.close(fig)

full=pd.read_csv(root/'outputs'/'spatial_oof_predictions.csv')
colors=['#0072B2','#E69F00','#009E73','#CC79A7','#D55E00']
fig,axes=plt.subplots(1,2,figsize=(8.4,5.1),sharex=True,sharey=True)
for ax,year in zip(axes,[2005,2009]):
    d=full[full.year.eq(year)]
    for fold in range(1,6):
        s=d[d.outer_fold.eq(fold)]
        ax.scatter(s.Long/1000,s.Lat/1000,c=colors[fold-1],s=11,linewidths=0,alpha=.9)
    ax.set_title(str(year),pad=10);ax.set_aspect('equal',adjustable='box')
    ax.xaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.grid(color='#e5e5e5',lw=.6);ax.set_axisbelow(True)
    ax.set_xlabel('Long field ÷ 1,000')
axes[0].set_ylabel('Lat field ÷ 1,000')
legend=[Line2D([0],[0],marker='o',linestyle='',color=c,markersize=7,label=f'Fold {i+1}') for i,c in enumerate(colors)]
fig.legend(handles=legend,loc='lower center',ncol=5,frameon=False,bbox_to_anchor=(.5,.025),fontsize=11)
fig.subplots_adjust(left=.12,right=.98,top=.90,bottom=.21,wspace=.14)
fig.savefig(out/'figure10_matched_spatial_folds.png',dpi=350)
plt.close(fig)
print('Generated Figure 7 and Figure 10 from exact model/fold data.')
