
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); isoX,_=S.load_iso(n,'X0')
d,mm,E=isoX[3]
a0=E[0]; Fv=E[1:]; s=Fv.sum(0)
Cold=-np.outer(a0,a0)+np.outer(a0,s)+np.outer(s,a0)+Fv.T@Fv
Cnew=Cold.copy(); Cnew[0,1]-=1; Cnew[1,0]-=1
K=np.zeros((50,50)); K[0,0]-=1
for i in range(1,50): K[0,i]+=1; K[i,0]+=1; K[i,i]+=1
print('E K E vs Cold',np.linalg.norm(E.T@K@E-Cold))
K[0,1]-=1; K[1,0]-=1
print('E K E vs Cnew',np.linalg.norm(E.T@K@E-Cnew))
print('E^T e0e1^T E vs outer(a0,a1)',np.linalg.norm(E.T@np.outer(np.eye(50)[0],np.eye(50)[1])@E-np.outer(a0,E[1])))
print('a0',a0[:3], 'a1',E[1][:3])
print('K[0,1] correction gives delta',np.linalg.norm(E.T@(np.outer(np.eye(50)[0],np.eye(50)[1])+np.outer(np.eye(50)[1],np.eye(50)[0]))@E - (np.outer(a0,E[1])+np.outer(E[1],a0))))
