import itertools,json,math,sys,os
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
P=7
B_LINES=[(1,b,c) for b in (2,3,4,5) for c in (2,3,4,5) if (b*c)%7 in (1,6)]
D3=[x for x in itertools.product((6,0,1),repeat=3) if any(x)]
def reduce_line(x,B):
    c=x[0]%7; return ((x[1]-c*B[1])%7,(x[2]-c*B[2])%7)
def S0(B): return set({reduce_line(x,B) for x in D3})|{(0,0)}
verts=list(itertools.product(range(7),repeat=2)); idx={v:i for i,v in enumerate(verts)}
print('verts',len(verts),'v0',verts[0],'v1',verts[1],'B0',B_LINES[0],'S0 size',len(S0(B_LINES[0])))
# GL2 stabilizer of S0
s0=S0(B_LINES[0]); stabs=[]
for a,b,c,d in itertools.product(range(7),repeat=4):
    if (a*d-b*c)%7==0: continue
    M=(a,b,c,d)
    img=set()
    for x in s0: img.add(((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7))
    if img==s0: stabs.append(M)
print('GL2 stabilizer of S0',len(stabs))
# perms: [M then translation]
perms=[]
for M in stabs:
    a,b,c,d=M
    base=[]
    for v in verts:
        y=((a*v[0]+b*v[1])%7,(c*v[0]+d*v[1])%7); base.append(idx[y])
    for t in itertools.product(range(7),repeat=2):
        perms.append(tuple(idx[((verts[base[i]][0]+t[0])%7,(verts[base[i]][1]+t[1])%7)] for i in range(49)))
print('perms',len(perms),'unique',len(set(perms)))
# verify every perm preserves adjacency of Q: S0 difference set
A=S0(B_LINES[0])
def isauto(p):
    # check for all i,j adjacency iff p(i),p(j) adjacency; optimize check differences for pairs
    for i in range(49):
        for j in range(49):
            if i==j: continue
            u=verts[i]; v=verts[j]; d=((v[0]-u[0])%7,(v[1]-u[1])%7)
            e1=verts[p[i]]; e2=verts[p[j]]; dd=((e2[0]-e1[0])%7,(e2[1]-e1[1])%7)
            if (d in A)!=(dd in A): return False
    return True
print('all perms automorphisms?',all(isauto(p) for p in perms))
# cliques from w1 and phase8 compare
clq=json.load(open(ROOT+'/runs/phase9/pod_l_lower/members/c7-l-w1/outputs/qh_max_cliques.json'))['cliques']
clq8=[]
with open(ROOT+'/runs/phase9/pod_l_lower/members/c7-l-w3/outputs/max_cliques.txt') as f:
    n=int(f.readline()); 
    for line in f:
        a=[int(x) for x in line.split()];
        if len(a)>=2: clq8.append(a[1:])
print('cliques w1',len(clq),'phase8',len(clq8),'same set?',set(map(lambda c:tuple(sorted(c)),clq))==set(map(lambda c:tuple(sorted(c)),clq8)))
known=json.load(open(ROOT+'/runs/phase8/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))
reps=known['reps']; binary=[m for m in reps if all(x in (0,1) for x in m) and sum(m)==22]
print('known reps',len(reps),'binary',len(binary),'all clique valid',all(all(sum(m[i] for i in C)<=4 for C in clq) for m in reps))
imgs=set()
for m in binary:
    for p in perms:
        im=tuple(m[p[i]] for i in range(49))
        if im[0]==1 and im[1]==0: imgs.add(im)
print('normalized distinct images u0=1,u1=0',len(imgs))
print('all images size22 binary u0=1,u1=0 valid clique?',all(sum(im)==22 and im[0]==1 and im[1]==0 and all(sum(im[i] for i in C)<=4 for C in clq) for im in imgs))
# verify every known binary orbit has normalized representative(s), and normalization logic support
print('all84 have normalized image?',all(any(tuple(m[p[i]] for i in range(49))[:2]==(1,0) for p in perms) for m in binary))
# count raw binary images total (for reference)
raw=set()
for m in binary:
    for p in perms: raw.add(tuple(m[p[i]] for i in range(49)))
print('raw binary images total',len(raw))
json.dump({'perms':len(perms),'stabilizer_gl2':len(stabs),'binary_orbits':len(binary),'normalized_distinct_images':len(imgs),'cliques':len(clq),'cliques_match_phase8':set(map(lambda c:tuple(sorted(c)),clq))==set(map(lambda c:tuple(sorted(c)),clq8)),'raw_binary_images':len(raw),'all_images_valid_clique':all(sum(im)==22 and im[0]==1 and im[1]==0 and all(sum(im[i] for i in C)<=4 for C in clq) for im in imgs)},open(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/outputs/audit_binary_a0_stats.json','w'),indent=1)
