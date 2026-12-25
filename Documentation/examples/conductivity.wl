light = Conductivity[chain, zero, Identity, "Period" -> 6];
{light["DrudeWeight"], Min[Select[light["Poles"], # > 0.1 &]]}