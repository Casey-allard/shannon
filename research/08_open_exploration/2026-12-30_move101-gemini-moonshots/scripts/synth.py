"""Synthesize a table at a fixed positive column. Search output needs replay."""
from ortools.sat.python import cp_model
from itertools import product
model=cp_model.CpModel()
J=range(7)
I=range(8)
# Retained digit, emitted digit.
x={(i,j,k):model.new_bool_var(f'x_{i}_{j}_{k}') for i,j,k in product(I,J,J)}
for a in J:
    clique=[0]+[1+(a+b)%7 for b in (0,2,4)]
    for j,k in product(J,J):
        model.add_at_most_one(x[i,(j+b)%7,(k+c)%7]
                              for i,b,c in product(clique,range(2),range(2)))
    model.add(sum(x[i,j,k] for i,j,k in product(clique,J,J))<=10)
# Rotate the common emitted alphabet to put one root occurrence at 0.
model.add(sum(x[0,j,0] for j in J)>=1)
v=[1000000,745165,806361,806361,806361,806361,745165,551526]
t=model.new_int_var(3164247,3317668,'rate')
for i in I:
    y=sum(v[1+j]*x[i,j,k] for j,k in product(J,J))+(v[0] if i else 0)
    model.add(y*1000000>=t*v[i])
model.maximize(t)
solver=cp_model.CpSolver()
solver.parameters.num_search_workers=1
class Output(cp_model.CpSolverSolutionCallback):
    def on_solution_callback(self):
        print(self.value(t),[[str(j)+str(k) for j,k in product(J,J)
              if self.value(x[i,j,k])] for i in I],flush=True)
status=solver.solve(model,Output())
print(solver.status_name(status),solver.best_objective_bound)
