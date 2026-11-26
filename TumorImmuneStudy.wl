Get[FileNameJoin[{DirectoryName[$InputFileName], "TumorImmuneModel.wl"}]];

BeginPackage["TumorImmuneStudy`", {"TumorImmuneModel`"}];

RunTumorImmuneStudy::usage =
  "RunTumorImmuneStudy[] returns the illustrative trajectories and endpoint sweep as tables, including headers.";

Begin["`Private`"];

RunTumorImmuneStudy[] := Module[
  {parameters, conditions, burdens, duration = 30, nkInitial, cd8Initial = 1/25,
    trajectoryBurden = 2/25, solutions, trajectory, endpoint, finalTumor},
  parameters = IllustrativeTumorImmuneParameters[];
  conditions = <|"full" -> parameters, "cd8_loss_disabled" -> Join[parameters, <|"d" -> 0|>]|>;
  burdens = Range[1, 40]/50;
  nkInitial = parameters["sigma"]/parameters["f"];

  solutions = Flatten[Table[
    {condition, burden, SolveTumorImmune[conditions[condition], {burden, nkInitial, cd8Initial}, duration,
      WorkingPrecision -> 36, AccuracyGoal -> 24, PrecisionGoal -> 20]},
    {condition, Keys[conditions]}, {burden, burdens}
  ], 1];
  If[AnyTrue[solutions, Last[#] === $Failed &], Return[$Failed]];

  trajectory = Flatten[Table[
    With[{condition = row[[1]], burden = row[[2]], solution = row[[3]]},
      Table[Join[{condition, burden, time}, #[time] & /@ solution], {time, 0, duration, 1/4}]
    ],
    {row, Select[solutions, #[[2]] == trajectoryBurden &]}
  ], 1];
  endpoint = Table[
    finalTumor = row[[3, 1]][duration];
    {row[[1]], row[[2]], finalTumor, finalTumor/row[[2]]},
    {row, solutions}
  ];
  If[Min[endpoint[[All, 3]]] <= 0 || Min[Flatten[trajectory[[All, 4 ;; 6]]]] < 0,
    Return[$Failed]
  ];

  <|
    "Trajectory" -> Prepend[N[trajectory], {"condition", "initial_tumor", "time", "tumor", "nk_activity", "cd8_activity"}],
    "Endpoint" -> Prepend[N[endpoint], {"condition", "initial_tumor", "final_tumor", "final_to_initial"}]
  |>
];

End[];
EndPackage[];
