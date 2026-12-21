# Files copied from openai/math

Source: https://github.com/openai/math, directory `lean/`, commit 3344da59991ed94f9ba711217b29c1d760badfa6
(merge of 2026-11-24; Lean v4.34.1, Mathlib d13f23b723b8a846827a245b89c10fc7d3f11612).

License: Apache License, Version 2.0. `LICENSE_OAI` is a verbatim copy of `lean/LICENSE` of that commit. The
original files carry no per-file copyright or license header; they are copied byte-identical (no header was
added), at the same relative paths, so that the bridge compiles unchanged inside OpenAI's tree.
`uv run statement_diff.py ANTHROPIC_ROOT OPENAI_ROOT` checks the byte identity.

The 93 files are the import cone of `OAI.Hierarchy.FlatPrices` (the module that defines
`OAI.Hierarchy.HasSpectralFlat`); it contains the cones of `OAI.LinearAlgebra.SpectralBooks.SpectralSpace`
(`SpectralPlacementPrices`) and `OAI.LinearAlgebra.SpectralBooks.PriceOrdinary` (`ordinary_sum_value_le`). The
cone needs Mathlib only. Lines per file:

```
   34  OAI/Hierarchy/FlatPrices.lean
  315  OAI/LinearAlgebra/MatrixMultiplication/Tensor/ComplexTensor.lean
   61  OAI/LinearAlgebra/SpectralBooks/BookDiagonalRaw.lean
   47  OAI/LinearAlgebra/SpectralBooks/BookRaw.lean
  198  OAI/LinearAlgebra/SpectralBooks/ClassComparison.lean
  141  OAI/LinearAlgebra/SpectralBooks/ComparisonExpansion.lean
   50  OAI/LinearAlgebra/SpectralBooks/ConcreteSpectrum.lean
   40  OAI/LinearAlgebra/SpectralBooks/ConvexOnPrice.lean
  201  OAI/LinearAlgebra/SpectralBooks/Crossing.lean
  141  OAI/LinearAlgebra/SpectralBooks/Cube.lean
  144  OAI/LinearAlgebra/SpectralBooks/CubeTable/CubeCost.lean
  161  OAI/LinearAlgebra/SpectralBooks/CubeTable/ManyRelocationPricing.lean
  103  OAI/LinearAlgebra/SpectralBooks/DepthLimit.lean
   49  OAI/LinearAlgebra/SpectralBooks/DiagonalProduct.lean
   71  OAI/LinearAlgebra/SpectralBooks/DimensionLaw.lean
  143  OAI/LinearAlgebra/SpectralBooks/Doubling.lean
  108  OAI/LinearAlgebra/SpectralBooks/Exterior/Exterior.lean
   56  OAI/LinearAlgebra/SpectralBooks/Exterior/Signs.lean
   49  OAI/LinearAlgebra/SpectralBooks/GroupedPower.lean
  100  OAI/LinearAlgebra/SpectralBooks/IndependentRelocation.lean
   65  OAI/LinearAlgebra/SpectralBooks/JointConvexity.lean
  189  OAI/LinearAlgebra/SpectralBooks/Levels.lean
   67  OAI/LinearAlgebra/SpectralBooks/Limit.lean
  115  OAI/LinearAlgebra/SpectralBooks/ManyRelocationDepth.lean
   91  OAI/LinearAlgebra/SpectralBooks/MarkedPower.lean
  168  OAI/LinearAlgebra/SpectralBooks/MarkedRelocation.lean
   80  OAI/LinearAlgebra/SpectralBooks/MovingIndependent.lean
   51  OAI/LinearAlgebra/SpectralBooks/MovingNode.lean
   53  OAI/LinearAlgebra/SpectralBooks/MultinomialExpansion.lean
   65  OAI/LinearAlgebra/SpectralBooks/NatSpectralExponent.lean
   76  OAI/LinearAlgebra/SpectralBooks/PartialDiagonal.lean
  261  OAI/LinearAlgebra/SpectralBooks/PermutationControl.lean
  152  OAI/LinearAlgebra/SpectralBooks/PermutationStretch.lean
   82  OAI/LinearAlgebra/SpectralBooks/PlacedCoupledRelocation.lean
   62  OAI/LinearAlgebra/SpectralBooks/PlacementPullback.lean
   53  OAI/LinearAlgebra/SpectralBooks/PolynomialOverhead.lean
   63  OAI/LinearAlgebra/SpectralBooks/PowerSpan.lean
  120  OAI/LinearAlgebra/SpectralBooks/PriceOrdinary.lean
  114  OAI/LinearAlgebra/SpectralBooks/Prices.lean
  133  OAI/LinearAlgebra/SpectralBooks/PriceSelection.lean
   76  OAI/LinearAlgebra/SpectralBooks/RawLogPrice.lean
  130  OAI/LinearAlgebra/SpectralBooks/RawPriceTransport.lean
  103  OAI/LinearAlgebra/SpectralBooks/SitePriceEval/StretchPriceModel.lean
   68  OAI/LinearAlgebra/SpectralBooks/SitePriceEval/StretchWordPrice.lean
  109  OAI/LinearAlgebra/SpectralBooks/SiteRestrictionBridge.lean
  122  OAI/LinearAlgebra/SpectralBooks/SiteSpectrum.lean
   72  OAI/LinearAlgebra/SpectralBooks/SiteTensor/AddLaws.lean
   77  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Collocation.lean
   43  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Diagonal.lean
   50  OAI/LinearAlgebra/SpectralBooks/SiteTensor/DiagonalEmbedding.lean
   81  OAI/LinearAlgebra/SpectralBooks/SiteTensor/DiagonalRaw.lean
   60  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Distrib.lean
  102  OAI/LinearAlgebra/SpectralBooks/SiteTensor/EndpointPrices.lean
  130  OAI/LinearAlgebra/SpectralBooks/SiteTensor/FiniteBound.lean
   72  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Identity.lean
  133  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Joint.lean
  172  OAI/LinearAlgebra/SpectralBooks/SiteTensor/MovingTensor.lean
  163  OAI/LinearAlgebra/SpectralBooks/SiteTensor/MovingTensorStep.lean
   44  OAI/LinearAlgebra/SpectralBooks/SiteTensor/MulLaws.lean
   77  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Nonzero.lean
   85  OAI/LinearAlgebra/SpectralBooks/SiteTensor/OneIndexRelocation.lean
   30  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Ops.lean
   46  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Padding.lean
   43  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Product.lean
   43  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Push.lean
   47  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Quotient.lean
   80  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Raw.lean
   53  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Restriction.lean
   78  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Select.lean
  213  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Split.lean
   61  OAI/LinearAlgebra/SpectralBooks/SiteTensor/Sum.lean
  110  OAI/LinearAlgebra/SpectralBooks/SiteTensor/SumDef.lean
   93  OAI/LinearAlgebra/SpectralBooks/SiteTensor/TensorGrouping.lean
   78  OAI/LinearAlgebra/SpectralBooks/SiteTensor/WireProduct.lean
   53  OAI/LinearAlgebra/SpectralBooks/SiteTransportChain.lean
  112  OAI/LinearAlgebra/SpectralBooks/SpectralSpace.lean
   70  OAI/LinearAlgebra/SpectralBooks/Spectrum.lean
  122  OAI/LinearAlgebra/SpectralBooks/StretchClassPrice.lean
   47  OAI/LinearAlgebra/SpectralBooks/StretchPrice.lean
  302  OAI/LinearAlgebra/SpectralBooks/StretchProducts.lean
  103  OAI/LinearAlgebra/SpectralBooks/StretchSupportedPrice.lean
   89  OAI/LinearAlgebra/SpectralBooks/StrictComparison.lean
   99  OAI/LinearAlgebra/SpectralBooks/SubadditiveSpectralBound.lean
  135  OAI/LinearAlgebra/SpectralBooks/SubsetPriceOrdinary.lean
   66  OAI/LinearAlgebra/SpectralBooks/TensorGroupAdd.lean
   51  OAI/LinearAlgebra/SpectralBooks/TensorGroupCompose.lean
   80  OAI/LinearAlgebra/SpectralBooks/TensorGroupRaw.lean
  116  OAI/LinearAlgebra/SpectralBooks/TensorSemiring.lean
   70  OAI/LinearAlgebra/SpectralBooks/TrivialSlots.lean
   55  OAI/LinearAlgebra/SpectralBooks/TrivialSlotsAdd.lean
   52  OAI/LinearAlgebra/SpectralBooks/WireSymmetry.lean
  118  OAI/LinearAlgebra/SpectralBooks/WireTransport.lean
   75  OAI/LinearAlgebra/SpectralBooks/ZariskiCurve.lean
 9031  total (93 files)
```

The files copied from anthropics/formal-math (`Nc/`, `Ov/`, `Paper/`; 17 files, commit
11b6c7e3c927df2658f513b6b68ea7f8929c62c5, directory `vp-vnp/`) keep their Apache-2.0 headers;
`LICENSE_ANTHROPIC` and `NOTICE_ANTHROPIC` are verbatim copies of `vp-vnp/LICENSE` and `vp-vnp/NOTICE`. The paper
`paper.pdf` that their NOTICE mentions is not included. Their changes are listed in `PORTING.md`.
