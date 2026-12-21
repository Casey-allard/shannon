import Init
namespace N
theorem qux : True := trivial
theorem uses_em (p : Prop) : p ∨ ¬p := Classical.em p
end N
