"""Plot only the two numerical proof tests. Run next to continuation.csv."""
import csv
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter

with open('continuation.csv',encoding='utf-8') as fh:
    rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(fh)]
assert len(rows)==161
mpl.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Sans',
                     'font.size':9,'axes.linewidth':.5,'axes.unicode_minus':True})
navy,teal,amber='#142D43','#036C6B','#A2461B'
fig,ax=plt.subplots(figsize=(6.6,2.6))
fig.subplots_adjust(left=.082,right=.981,top=.844,bottom=.215)
x=[row['r'] for row in rows]
ax.set_xlim(-.8,.8)
ax.set_ylim(.46,3.5)
ax.set_xticks([i/5 for i in range(-4,5)])
ax.set_yticks([.5,1,1.5,2,2.5,3,3.5])
ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
ax.tick_params(axis='both',colors=navy,labelsize=8,length=0,pad=4)
ax.set_xlabel('Payoff correlation $r$',color=navy,labelpad=4)
ax.grid(axis='y',lw=.45,color='#D5DFE3')
ax.axhspan(.46,1,facecolor='#EAF6F4',zorder=-3)
ax.axhline(1,color=amber,lw=1,ls=(0,(3,2)))
ax.axvline(0,color='#A3B9C6',lw=.5)
ax.plot(x,[row['original_test'] for row in rows],color=navy,lw=1.6,label='Original estimate')
ax.plot(x,[row['balanced_test'] for row in rows],color=teal,lw=2,label='Balanced estimate')
ids=[i for i,row in enumerate(rows) if row['r'] in [-.45,-.25,.4]]
assert len(ids)==3
ax.scatter([x[i] for i in ids],[rows[i]['balanced_test'] for i in ids],color=teal,
           edgecolors='white',lw=1,s=36,zorder=5,label='Isolated root checks')
ax.annotate('1.033 at −0.45',xy=(-.45,rows[ids[0]]['balanced_test']),xytext=(-.27,2.64),
            arrowprops=dict(arrowstyle='-',lw=.8,color=teal,shrinkB=4),
            color=teal,fontsize=8)
ax.text(.18,2.14,'The test requires a value below 1',color=amber,fontsize=8)
ax.annotate('',xy=(.53,1),xytext=(.53,2.1),
            arrowprops=dict(arrowstyle='->',lw=.7,color=amber))
ax.legend(ncol=3,loc='lower center',bbox_to_anchor=(.5,1.02),borderaxespad=0,
          frameon=False,columnspacing=1.5,fontsize=8.3,labelcolor=navy)
for name,spine in ax.spines.items():
    spine.set_visible(name=='bottom')
    spine.set_edgecolor('#94ACBB')
fig.savefig('determinant_tests.pdf',metadata={'CreationDate': None,'ModDate': None,
             'Title':'Sufficient determinant tests, numerical continuation'})
print("Figure drawn from 161 rows, with three marked scalar-root checks")
