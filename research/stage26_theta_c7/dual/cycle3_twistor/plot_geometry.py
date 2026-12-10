"""Draw the exact torus packing and the three-coordinate incidence obstruction."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Patch, Rectangle
from check_incidence import audit, close, cross


def grid(ax, ticks):
    ax.set_xlim(0,7)
    ax.set_ylim(0,7)
    ax.set_aspect('equal')
    ax.set_xticks([i+0.5 for i in range(7)],ticks)
    ax.set_yticks([i+0.5 for i in range(7)],ticks)
    ax.tick_params(length=0,pad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)


if __name__ == '__main__':
    occupied = audit()
    plt.rcParams.update({'font.size':12,'font.family':'DejaVu Sans','text.color':'#193244',
                         'axes.labelcolor':'#193244','xtick.color':'#193244','ytick.color':'#193244'})
    fig, (left,right) = plt.subplots(1,2,figsize=(10.8,5.15),facecolor='white')
    fig.subplots_adjust(left=.065,right=.97,top=.83,bottom=.19,wspace=.27)
    left.set_title('Ten disjoint squares on the torus',loc='left',weight='bold',fontsize=15,pad=12)
    palette = ['#8dd3c7','#f5d997','#bebada','#ee9d94','#92bcdc',
               '#f7bd83','#b4d395','#edbed8','#b5c9cd','#c6add7']
    for i in range(7):
        for j in range(7):
            idx = occupied.get((i,j))
            color = palette[idx] if idx is not None else '#f3f5f5'
            left.add_patch(Rectangle((i,j),1,1,facecolor=color,edgecolor='white',linewidth=1.4))
            if idx is not None:
                left.text(i+.5,j+.5,chr(ord('A')+idx),ha='center',va='center',size=12,weight='semibold')
    grid(left, list(map(str,range(7))))
    left.set_xlabel('First coordinate')
    left.set_ylabel('Second coordinate')
    right.set_title('Seven words in three coordinates',loc='left',weight='bold',fontsize=15,pad=12)
    labels=['0','+e₁','−e₁','+e₂','−e₂','+e₃','−e₃']
    words=cross()
    for i,x in enumerate(words):
        for j,y in enumerate(words):
            color = '#a9d6ce' if close(x,y) else '#c44935'
            right.add_patch(Rectangle((j,6-i),1,1,facecolor=color,edgecolor='white',linewidth=1.4))
    grid(right,labels)
    right.set_yticklabels(labels[::-1])
    right.legend(handles=[Patch(color='#a9d6ce',label='Confusable'),Patch(color='#c44935',label='Distinguishable')],
                 ncol=2,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.07),fontsize=11)
    fig.text(.065,.045,'Opposite edges of the grid are identified. Each letter marks one four-cell square.',fontsize=11)
    fig.savefig(Path(__file__).with_name('heptagon_geometry.png'),dpi=170,facecolor='white')
