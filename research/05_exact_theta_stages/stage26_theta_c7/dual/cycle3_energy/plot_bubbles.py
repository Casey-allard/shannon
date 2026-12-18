"""Geometric comparison of an octahedral cavity and the Voronoi region of a seventh center."""
from itertools import combinations, product
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def perspective(axis, points, edges, extent):
    axis.set_proj_type('ortho')
    axis.view_init(elev=22, azim=-62)
    for i,j in edges:
        a, b = points[i], points[j]
        axis.plot(*zip(a,b), color='#477776', linewidth=1.45)
    axis.set(xlim=(-extent,extent),ylim=(-extent,extent),zlim=(-extent,extent))
    axis.set_box_aspect((1,1,1))
    axis.set_axis_off()


def slice_drawing(axis):
    a = np.sqrt(2)
    for x,y in [(a,0),(-a,0),(0,a),(0,-a)]:
        axis.add_patch(Circle((x,y),1,facecolor='#bad9d5',edgecolor='#477776',linewidth=1.5))
    # The four inward arcs meet at (±1/sqrt(2), ±1/sqrt(2)).
    arcs = []
    for angle in (0,np.pi/2,np.pi,3*np.pi/2):
        t = np.linspace(np.pi+angle+np.pi/4, np.pi+angle-np.pi/4, 65)
        arcs.extend(zip(a*np.cos(angle)+np.cos(t), a*np.sin(angle)+np.sin(t)))
    axis.add_patch(Polygon(arcs,closed=True,facecolor='#fff3c6',edgecolor='#477776',linewidth=1.2))
    axis.add_patch(Circle((0,0),a-1,facecolor='#f3a64c',edgecolor='#b56b28',linewidth=1.5))
    axis.plot(0,0,'.',color='#253b4c',markersize=4)
    axis.set(xlim=(-1.2,1.2),ylim=(-1.2,1.2),aspect='equal')
    axis.set_axis_off()


def planar_ring(axis):
    for angle in np.arange(6)*np.pi/3:
        axis.add_patch(Circle((2*np.cos(angle),2*np.sin(angle)),1,facecolor='#bad9d5',
                              edgecolor='#477776',linewidth=1.5))
    axis.add_patch(Circle((0,0),1,facecolor='#f3a64c',edgecolor='#b56b28',linewidth=1.5))
    angles = np.arange(6)*np.pi/3 + np.pi/6
    vertices = np.column_stack((np.cos(angles),np.sin(angles))) / np.cos(np.pi/6)
    axis.add_patch(Polygon(vertices,fill=False,edgecolor='#283e4f',linestyle='--',linewidth=1.1))
    axis.set(xlim=(-3.1,3.1),ylim=(-3.1,3.1),aspect='equal')
    axis.set_axis_off()


def main():
    fig = plt.figure(figsize=(12,3.55), dpi=150, layout='constrained')
    axes = [fig.add_subplot(1,4,i+1,projection='3d' if i in (1,3) else None) for i in range(4)]
    planar_ring(axes[0])
    directions = np.vstack((np.eye(3),-np.eye(3)))
    octa_edges = [(i,j) for i,j in combinations(range(6),2) if np.dot(directions[i],directions[j]) == 0]
    perspective(axes[1],directions,octa_edges,0.99)
    tetra = np.vstack((np.zeros(3),directions[0],directions[4],directions[2]))
    triangular_faces = [tetra[list(face)] for face in combinations(range(4),3)]
    axes[1].add_collection3d(Poly3DCollection(triangular_faces,facecolors='#f1b15f',alpha=0.35,edgecolors='#bd792f'))
    for v in directions:
        axes[1].plot(*zip((0,0,0),v),color='#b48144',linewidth=1,linestyle=':')
    axes[1].scatter(*directions.T,s=44,color='#387c77',depthshade=False)
    axes[1].scatter(0,0,0,s=38,color='#c57732',depthshade=False)
    slice_drawing(axes[2])
    corners = np.array(list(product((-0.5,0.5),repeat=3)))
    cube_edges = [(i,j) for i,j in combinations(range(8),2) if np.sum(corners[i]!=corners[j]) == 1]
    perspective(axes[3],corners,cube_edges,0.92)
    axes[3].scatter(*directions.T,s=20,color='#387c77',depthshade=False)
    axes[3].scatter(0,0,0,s=45,color='#e89135',depthshade=False)
    for v in directions:
        axes[3].plot(*zip((0,0,0),v),color='#9ca9a9',linewidth=0.7,linestyle=':')
    titles = ['Six neighbors in a plane','Six neighbors on three axes','Middle slice in 3D','Central cell in 3D']
    footers = ['Six curved gaps and a hexagonal cell.','One of eight tetrahedral sectors is shaded.',
               'The largest central radius is 0.414 R.','Six perpendicular bisectors bound a cube.']
    for axis,title,footer in zip(axes,titles,footers,strict=True):
        axis.set_title(title,weight='bold',fontsize=11,color='#193647',pad=9)
        if hasattr(axis,'text2D'):
            axis.text2D(0.5,-0.04,footer,transform=axis.transAxes,ha='center',fontsize=8,color='#193647')
        else:
            axis.text(0.5,-0.04,footer,transform=axis.transAxes,ha='center',fontsize=8,color='#193647')
    fig.savefig(Path(__file__).with_name('bubbles_and_origin.png'),bbox_inches='tight',facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
