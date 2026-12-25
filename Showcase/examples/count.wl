Table[{μ, 2 Count[Eigenvalues[GreenMatrix[g /. {t -> 1., U -> 10.}, μ]], _?Positive]},
  {μ, {-4, -2, 0, 2, 4}}]