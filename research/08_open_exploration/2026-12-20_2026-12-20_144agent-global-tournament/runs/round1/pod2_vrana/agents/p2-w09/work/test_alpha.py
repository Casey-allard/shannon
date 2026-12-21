import numpy as np, time, sys
sys.path.insert(0,'work')
from probe1 import cycle, complement, strong, alpha_exact, omega, petersen
C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
for name,A in [('C5sq',strong(C5,C5)),('C7sq',strong(C7,C7)),('C7xCb7',strong(C7,Cb7))]:
    t0=time.time(); a=alpha_exact(A); t1=time.time(); w=omega(A); t2=time.time()
    print(name,'n',A.shape[0],'alpha',a,'omega',w,'times',round(t1-t0,2),round(t2-t1,2),flush=True)
