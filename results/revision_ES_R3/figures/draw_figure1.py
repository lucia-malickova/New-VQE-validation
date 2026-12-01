from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
s=Path(__file__).resolve().parent
# Diagram, monochromatic, numbered handoffs, no dangling arrows.
fig,ax=plt.subplots(figsize=(7.0,1.9)); ax.set(xlim=(0,7),ylim=(0,1.9)); ax.axis('off')
xs=[.05,1.88,3.71,5.54]; w=1.40
items=[('Reduced-space\noptimization',r'$\{U^\dagger A_kU,\theta_k\}$'),('Full-space\nfermionic ansatz',r'$\prod_k e^{\theta_k A_k}$'),('Synthesized\nqubit circuit',r'$|\Psi_{\mathrm{circ}}\rangle$'),('Measurement\n / estimator',r'$\widehat{E}$')]
for x,(a,b) in zip(xs,items):
    ax.add_patch(FancyBboxPatch((x,.86),w,.83,boxstyle='round,pad=0.025,rounding_size=0.045',edgecolor='#333333',facecolor='#f3f3f3',linewidth=1.0))
    ax.text(x+w/2,1.42,a,ha='center',va='center',fontsize=9.4,weight='semibold'); ax.text(x+w/2,1.03,b,ha='center',va='center',fontsize=10.2)
for i,lab in enumerate(['I','II','III']):
    x=xs[i]+w; z=xs[i+1]; ax.add_patch(FancyArrowPatch((x+.025,1.24),(z-.025,1.24),arrowstyle='-|>',mutation_scale=11,color='#333333',lw=1.05)); ax.text((x+z)/2,1.50,lab,ha='center',fontsize=9.5,weight='bold')
for x,txt in [(1.66,'I. Representation\ncheck $QA_kP=0$'),(3.50,'II. Synthesis\nstate and symmetry'),(5.33,'III. Estimation\naccuracy and uncertainty')]: ax.text(x,.46,txt,ha='center',va='center',fontsize=9)
fig.subplots_adjust(0,0,1,1);fig.savefig(s/'fig1_validation_hierarchy.pdf',bbox_inches='tight',pad_inches=.05);plt.close(fig)
