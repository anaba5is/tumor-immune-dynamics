Get[FileNameJoin[{DirectoryName[$InputFileName], "TumorImmuneModel.wl"}]];

parameters = IllustrativeTumorImmuneParameters[];
nkBaseline = parameters["sigma"]/parameters["f"];
initial = {1/5, nkBaseline, 1/30};
referenceCD8Loss[tumor_, cd8_] := With[{ratioPower = (cd8/tumor)^parameters["ell"]},
  parameters["d"] tumor ratioPower/(parameters["s"] + ratioPower)
];
referenceLoss = referenceCD8Loss[initial[[1]], initial[[3]]];
origin = {0, nkBaseline, 0};
lossFree = Join[parameters, <|"c" -> 0, "d" -> 0|>];
analyticTumor[t_] := 1/(parameters["b"] + (1/initial[[1]] - parameters["b"]) Exp[-parameters["a"] t]);
solverOptions = {WorkingPrecision -> 30, AccuracyGoal -> 15, PrecisionGoal -> 15};
isolated = SolveTumorImmune[lossFree, initial, 15, solverOptions];
boundary = SolveTumorImmune[parameters, origin, 15, solverOptions];
full = SolveTumorImmune[parameters, initial, 15, solverOptions];
fullFine = SolveTumorImmune[parameters, initial, 15,
  WorkingPrecision -> 42, AccuracyGoal -> 21, PrecisionGoal -> 21];

If[!AllTrue[{isolated, boundary, full, fullFine}, MatchQ[#, {_InterpolatingFunction ..}] &],
  Print["A numerical check could not obtain a full solution."]; Exit[1]
];

report = TestReport[{
  VerificationTest[
    Max[Abs[N[CD8TumorLoss[#, #2, parameters] - referenceCD8Loss[#, #2]] & @@@
      {{1/5, 1/30}, {1/30, 1/5}}]] < 10^-14,
    True, TestID -> "Both numeric branches agree with equation D"
  ],
  VerificationTest[
    {CD8TumorLoss[0, 0, parameters], CD8TumorLoss[0, 1, parameters], CD8TumorLoss[1, 0, parameters]},
    {0, 0, 0}, TestID -> "Loss vanishes on either boundary"
  ],
  VerificationTest[
    0 <= CD8TumorLoss[10^-12, 1, parameters] <= parameters["d"] 10^-12,
    True, TestID -> "Absolute loss remains bounded near zero tumor"
  ],
  VerificationTest[
    Abs[N[Last[TumorImmuneRHS[initial, parameters]] -
      (-parameters["m"] initial[[3]] + parameters["j"] referenceLoss^2/(parameters["k"] + referenceLoss^2) initial[[3]]
      - parameters["q"] initial[[3]] initial[[1]] + parameters["r"] initial[[2]] initial[[1]])]] < 10^-14,
    True, TestID -> "CD8 recruitment uses squared total loss"
  ],
  VerificationTest[
    TumorImmuneRHS[origin, parameters], {0, 0, 0}, TestID -> "Tumor-free equilibrium"
  ],
  VerificationTest[
    Max[Abs[Table[isolated[[1]][t] - analyticTumor[t], {t, 0, 15}]]] < 10^-10,
    True, TestID -> "Without immune loss the tumor follows its logistic solution"
  ],
  VerificationTest[
    Max[Abs[Flatten[Table[(#[t] & /@ boundary) - origin, {t, 0, 15}]]]] < 10^-12,
    True, TestID -> "Tumor-free initial state remains at equilibrium"
  ],
  VerificationTest[
    Min[Flatten[Table[#[t] & /@ full, {t, 0, 15, 1/8}]]] >= 0,
    True, TestID -> "Illustrative solution stays nonnegative at sampled times"
  ],
  VerificationTest[
    Max[Abs[Flatten[Table[(#[t] & /@ full) - (#[t] & /@ fullFine), {t, 0, 15, 1/8}]]]] < 10^-10,
    True, TestID -> "Higher solver precision agrees on the sampled trajectory"
  ],
  VerificationTest[
    Quiet[SolveTumorImmune[Join[parameters, <|"s" -> 0|>], initial, 15], SolveTumorImmune::params],
    $Failed, TestID -> "Nonpositive loss denominator parameter is rejected"
  ],
  VerificationTest[
    Quiet[SolveTumorImmune[parameters, {-1, nkBaseline, 0}, 15], SolveTumorImmune::domain],
    $Failed, TestID -> "Negative starting tumor is rejected"
  ]
}];

failedTests = Select[report["Results"], #["Outcome"] =!= "Success" &];
Print[Length[report["Results"]] - Length[failedTests], " passed, ", Length[failedTests], " failed."];
If[!TrueQ[report["ReportSucceeded"]],
  Scan[Print[#["TestID"], " | ", #["Outcome"], " | actual: ", #["ActualOutput"]] &, failedTests]
];
Exit[If[TrueQ[report["ReportSucceeded"]], 0, 1]];
