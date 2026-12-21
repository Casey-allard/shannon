import Init
namespace N
theorem qux : True := trivial
theorem uses_em (p : Prop) : p ∨ ¬p := Classical.em p
end N

#print axioms N.qux
#print axioms N.uses_em
