"""Regenerate Figure 1 and its table from continuation.csv in the current directory."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter

with open("continuation.csv", encoding="utf-8") as stream:
    rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
assert len(rows) == 161
for i, row in enumerate(rows):
    r = row["r"]
    assert abs((i - 80)/100 - r) < 1e-12
    # At the symmetric stationary law, balanced = (1+|r|) sigma_0.
    sigma = row["balanced_test"]/(1 + abs(r))
    row["signed_test"] = (1 + max(r,0))*sigma
    assert row["signed_test"] <= row["balanced_test"] + 1e-14
    assert row["max_abs_residual"] < 1e-9
points = [-80, -50, -45, -40, -20, 0, 20, 40, 80]
with open("comparison_rows.tex", "w", encoding="ascii") as stream:
    for pt in points:
        q=rows[pt+80]
        vals=[pt/100, q["S_candidate"], q["p_candidate"], q["unit_threshold"],
              q["original_test"], q["balanced_test"], q["signed_test"]]
        labels=[f"{v:.{d}f}" for v,d in zip(vals,[2,6,6,5,5,5,5])]
        stream.write("$"+labels[0]+"$ & "+" & ".join(labels[1:])+r"\\"+"\n")
mpl.rcParams.update({"pdf.fonttype":42,"font.family":"DejaVu Sans",
                     "font.size":9,"axes.linewidth":.5,"axes.unicode_minus":True})
navy,teal,amber="#142D43","#036C6B","#AD5523"
fig,ax=plt.subplots(figsize=(6.55,2.76))
fig.subplots_adjust(left=.072,right=.978,top=.856,bottom=.204)
x=[q["r"] for q in rows]
ax.set(xlim=(-.8,.8), ylim=(.43,3.5), xticks=[i/5 for i in range(-4,5)],
       yticks=[.5,1,1.5,2,2.5,3,3.5])
ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
ax.tick_params(axis="both",colors=navy,labelsize=8,length=0,pad=4)
ax.set_xlabel("Payoff correlation $r$",color=navy,labelpad=5)
ax.grid(axis="y",lw=.42,color="#D5DFE3")
ax.axhspan(.43,1,facecolor="#EAF6F4",zorder=-3)
ax.axhline(1,color="#526A75",lw=.8,ls=(0,(2,2)))
ax.axvline(0,color="#A3B9C6",lw=.5)
ax.plot(x,[q["original_test"] for q in rows],color=navy,lw=1.55,label="Original")
ax.plot(x,[q["signed_test"] for q in rows],color=teal,lw=2.4,label="Signed")
ax.plot(x,[q["balanced_test"] for q in rows],color=amber,lw=1.4,ls=(0,(4,2.4)),label="Balanced")
ax.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1.015),borderaxespad=0,
          frameon=False,columnspacing=2.3,fontsize=8.7,labelcolor=navy)
q=rows[35]
for key,co,xx,yy in [("balanced_test",amber,-.32,2.64),("signed_test",teal,-.25,1.92)]:
    y=q[key]
    ax.scatter([-.45],[y],color=co,s=30,edgecolor="white",lw=.8,zorder=5)
    ax.annotate(f"{y:.3f} at −0.45",xy=(-.45,y),xytext=(xx,yy),
                arrowprops=dict(arrowstyle="-",lw=.75,color=co,shrinkB=4),color=co,fontsize=8)
ax.annotate("Signed and balanced agree for $r\\geq 0$",xy=(.29,rows[109]["signed_test"]),
            xytext=(.035,2.60),color=teal,fontsize=8,
            arrowprops=dict(arrowstyle="-",color=teal,lw=.75,shrinkB=3))
for name,spine in ax.spines.items():
    spine.set_visible(name=="bottom")
    spine.set_edgecolor("#94ACBB")
fig.savefig("signed_comparison.pdf",metadata={"CreationDate":None,"ModDate":None,
             "Title":"Three sufficient determinant bounds on the same stationary solutions"})
print("Three determinant tests on 161 grid values. Table regenerated at nine points.")
print("Maximum signed value on the scanned grid",max(q["signed_test"] for q in rows))

