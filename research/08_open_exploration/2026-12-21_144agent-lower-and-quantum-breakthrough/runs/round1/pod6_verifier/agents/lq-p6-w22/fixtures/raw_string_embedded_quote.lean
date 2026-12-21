-- Real-Lean-valid: `sorry` is inside a raw string literal with an embedded quote.
def rawWithQuote := r#"a " sorry b"#
#check rawWithQuote
