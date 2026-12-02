# driver: sets the three required globals, then reads the (de-quit'ed) script
if not IsBoundGlobal("type") then type := "A"; fi;
if not IsBoundGlobal("rank") then rank := 2; fi;
if not IsBoundGlobal("deletion") then deletion := [1]; fi;
if not IsBoundGlobal("LogToFileOn") then LogToFileOn := false; fi;
Read("qlieinduction.g");
