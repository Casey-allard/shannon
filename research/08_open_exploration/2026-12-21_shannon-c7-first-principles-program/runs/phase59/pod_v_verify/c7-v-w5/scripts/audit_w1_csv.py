import csv,glob,os,math,json,itertools
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..','..'))
CP=os.path.join(ROOT,'pod_e_entropy','members','c7-e-w1','outputs','cpp_chunks')
rows=[]
def enc(s): return (((((s[0]*7+s[1])*7+s[2])*7+s[3])*7+s[4])*7+s[5])
def dec(i):
 s=[0]*6
 for k in range(5,-1,-1): s[k]=i%7; i//=7
 return tuple(s)
for f in sorted(glob.glob(os.path.join(CP,'chunk_*.csv'))):
 with open(f) as fh:
  for r in csv.reader(fh):
   if len(r)!=11: print('BADLEN',f,len(r)); continue
   s=tuple(int(x) for x in r[:6]); rows.append((s,int(r[6]),*[float(x) for x in r[7:]]))
allidx={enc(s) for s,_,_,_,_,_ in rows}
canon={0}
for i in range(1,117649):
 s=dec(i); ns=tuple((-x)%7 for x in s)
 if i<=enc(ns): canon.add(i)
print('rows',len(rows),'unique_s',len(allidx),'missing_canon',len(canon-allidx),'extra',len(allidx-canon),'s0_in',enc((0,0,0,0,0,0)) in allidx)
# s~-s symmetric completion
full=set(allidx)|{enc(tuple((-x)%7 for x in dec(i))) for i in allidx}
print('full_orbit_count',len(full),'missing_full',len(set(range(117649))-full))
# column names assumed s0..s5,D,R2,Rphi,RJ,Rfull
for label,sel in [('canonical',rows)]:
 miR=min(sel,key=lambda r:r[3]); maR=max(sel,key=lambda r:r[3]); miR2=min(sel,key=lambda r:r[2]); maR2=max(sel,key=lambda r:r[2]); miD=min(sel,key=lambda r:r[1]); maD=max(sel,key=lambda r:r[1]);
 print('minRphi',miR); print('maxRphi',maR); print('minR2',miR2); print('maxR2',maR2); print('minD',miD[:3],'maxD',maD[:3])
 print('below_n18',sum(r[3]<0.859365582298 for r in sel),'below_n9',sum(r[3]<0.429682791149 for r in sel),'Rphi_le0',sum(r[3]<=0 for r in sel),'R2_le0',sum(r[2]<=0 for r in sel),'below_additive_record',sum(r[3]<0.9989360993582488 for r in sel))
 print('D_distinct',len({r[1] for r in sel}))
 from collections import Counter
 print('top10_Rphi', [ (list(r[0]),r[1],r[2],r[3],r[4],r[5]) for r in sorted(sel,key=lambda r:r[3])[:10]])
 print('top10_R2', [ (list(r[0]),r[1],r[2],r[3]) for r in sorted(sel,key=lambda r:r[2])[:10]])
 # histogram Rphi bins
 bins=[.85,.9,.95,.98,.99,1.0,1.01,1.02,1.05,1.1,1.15,1.2,1.3,1.5]; print('Rphi_bins',[(b,sum(r[3]<b for r in sel)) for b in bins])
 # compare canonical mirror count
 print('orbit double check zero',enc((0,0,0,0,0,0)))
