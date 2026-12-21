import Init
def foo : Nat := 1
inductive Bar | a | b
theorem baz : True := trivial
namespace N
theorem qux : True := trivial
end N
#print axioms foo
#print axioms Bar.a
#print axioms Bar
#print axioms baz
#print axioms N.qux
#print axioms Nat.add
