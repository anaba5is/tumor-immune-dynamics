projectDirectory = DirectoryName[$InputFileName];
Get[FileNameJoin[{projectDirectory, "TumorImmuneStudy.wl"}]];

study = RunTumorImmuneStudy[];
If[study === $Failed, Print["The illustrative sweep did not return valid trajectories."]; Exit[1]];

resultDirectory = FileNameJoin[{projectDirectory, "results"}];
If[!DirectoryQ[resultDirectory], CreateDirectory[resultDirectory]];

(* The text fields are fixed condition names and headers. Use standard scientific notation for numeric fields. *)
csvField[value_String] := value;
csvField[value_?NumberQ] := StringReplace[ToString[value, InputForm], "*^" -> "e"];
writeTable[path_, rows_] := Module[{stream, status},
  stream = OpenWrite[path];
  If[stream === $Failed, Return[$Failed]];
  status = Check[
    WriteString[stream, StringRiffle[(StringRiffle[csvField /@ #, ","] & /@ rows), "\n"], "\n"],
    $Failed
  ];
  If[Close[stream] === $Failed, Return[$Failed]];
  status
];

exports = {
  writeTable[FileNameJoin[{resultDirectory, "trajectory.csv"}], study["Trajectory"]],
  writeTable[FileNameJoin[{resultDirectory, "endpoint-sweep.csv"}], study["Endpoint"]]
};
If[MemberQ[exports, $Failed], Exit[1]];
Print["Exported ", Length[study["Trajectory"]] - 1, " trajectory rows and ",
  Length[study["Endpoint"]] - 1, " endpoint rows."];
Exit[0];
