BeginPackage["TumorImmuneModel`"];

CD8TumorLoss::usage =
  "CD8TumorLoss[tumor, cd8, parameters] gives the total CD8-mediated tumor loss rate.";
TumorImmuneRHS::usage =
  "TumorImmuneRHS[{tumor, nk, cd8}, parameters] gives the three state derivatives.";
SolveTumorImmune::usage =
  "SolveTumorImmune[parameters, {tumor, nk, cd8}, duration] returns three interpolating functions in state order.";
IllustrativeTumorImmuneParameters::usage =
  "IllustrativeTumorImmuneParameters[] returns an uncalibrated parameter set for demonstrating the model.";

Begin["`Private`"];

IllustrativeTumorImmuneParameters[] := <|
  "a" -> 9/20, "b" -> 1, "c" -> 9/20,
  "sigma" -> 3/25, "f" -> 7/20, "g" -> 1/2, "h" -> 9/100, "p" -> 7/20,
  "m" -> 1/4, "j" -> 3/5, "k" -> 3/200, "q" -> 13/20, "r" -> 3/50,
  "d" -> 19/20, "s" -> 7/20, "ell" -> 5/4
|>;

CD8TumorLoss[tumor_?NumericQ, cd8_?NumericQ, parameters_Association] :=
  With[{d = parameters["d"], s = parameters["s"], ell = parameters["ell"]},
    Which[
      tumor <= 0 || cd8 <= 0 || d == 0, 0,
      cd8 > tumor, d tumor/(1 + s (tumor/cd8)^ell),
      True,
        With[{ratioPower = (cd8/tumor)^ell},
          d tumor ratioPower/(s + ratioPower)
        ]
    ]
  ];

TumorImmuneRHS[{tumor_, nk_, cd8_}, parameters_Association] :=
  With[{loss = CD8TumorLoss[tumor, cd8, parameters]},
    {
      parameters["a"] tumor (1 - parameters["b"] tumor) - parameters["c"] nk tumor - loss,
      parameters["sigma"] - parameters["f"] nk
        + parameters["g"] tumor^2/(parameters["h"] + tumor^2) nk
        - parameters["p"] nk tumor,
      -parameters["m"] cd8 + parameters["j"] loss^2/(parameters["k"] + loss^2) cd8
        - parameters["q"] cd8 tumor + parameters["r"] nk tumor
    }
  ];

Options[SolveTumorImmune] = {
  WorkingPrecision -> MachinePrecision, AccuracyGoal -> Automatic, PrecisionGoal -> Automatic
};
SolveTumorImmune::params = "Supply the 16 model parameters as real nonnegative values, with h, k, s, and ell strictly positive.";
SolveTumorImmune::domain = "Supply three real nonnegative initial states and a strictly positive duration.";

nonnegativeRealQ[value_] := NumericQ[value] && TrueQ[Im[value] == 0] && TrueQ[value >= 0];

SolveTumorImmune[parameters_Association, initial_List, duration_, OptionsPattern[]] :=
  Module[{required = Keys[IllustrativeTumorImmuneParameters[]], time, tumor, nk, cd8, equations},
    If[Sort[Keys[parameters]] =!= Sort[required] || !AllTrue[Values[parameters], nonnegativeRealQ]
      || !AllTrue[Lookup[parameters, {"h", "k", "s", "ell"}], TrueQ[# > 0] &],
      Message[SolveTumorImmune::params]; Return[$Failed]
    ];
    If[Length[initial] != 3 || !AllTrue[initial, nonnegativeRealQ]
      || !nonnegativeRealQ[duration] || !TrueQ[duration > 0],
      Message[SolveTumorImmune::domain]; Return[$Failed]
    ];
    equations = Join[
      Thread[{tumor'[time], nk'[time], cd8'[time]} ==
        TumorImmuneRHS[{tumor[time], nk[time], cd8[time]}, parameters]],
      Thread[{tumor[0], nk[0], cd8[0]} == initial]
    ];
    Check[
      NDSolveValue[equations, {tumor, nk, cd8}, {time, 0, duration},
        WorkingPrecision -> OptionValue[WorkingPrecision], AccuracyGoal -> OptionValue[AccuracyGoal],
        PrecisionGoal -> OptionValue[PrecisionGoal], InterpolationOrder -> All, MaxSteps -> Infinity],
      $Failed
    ]
  ];

End[];
EndPackage[];
