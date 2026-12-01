using System;
using System.IO;
using System.Reflection;
using System.Collections.Generic;
class Probe {
 static int Main(string[] args) {
  var paths = new Dictionary<string,string>(StringComparer.OrdinalIgnoreCase);
  foreach (string path in Directory.GetFiles(args[0],"*",SearchOption.AllDirectories)) {
   try { var name=AssemblyName.GetAssemblyName(path); if (!paths.ContainsKey(name.Name)) paths[name.Name]=path; } catch {}
  }
  AppDomain.CurrentDomain.AssemblyResolve+=(s,e)=> { string path; return paths.TryGetValue(new AssemblyName(e.Name).Name,out path) ? Assembly.LoadFrom(path) : null; };
  var quant=Assembly.LoadFrom(paths["Clearcore2.QuantLibrary"]);
  Console.WriteLine("Quant: "+quant.FullName);
  foreach (var name in quant.GetReferencedAssemblies()) if (!name.Name.StartsWith("System") && name.Name != "mscorlib") Console.WriteLine(name.Name+": "+(paths.ContainsKey(name.Name)?"present":"MISSING"));
  try {
   var type=quant.GetType("Clearcore2.QuantLibrary.Integration.MQLIntegrationParameters",true);
   var parameters=Activator.CreateInstance(type);
   Console.WriteLine("MQL parameter construction: OK");
   Console.WriteLine("MQL properties: "+type.GetProperty("BaselineSubtractionHalfWindow").GetValue(parameters,null));
  } catch (Exception error) { Console.WriteLine("MQL construction: "+error.GetBaseException().GetType().Name+": "+error.GetBaseException().Message); }
  try {
   var options=Activator.CreateInstance(quant.GetType("Clearcore2.QuantLibrary.Regression.Auto.RegressionOptions",true));
   var type=quant.GetType("Clearcore2.QuantLibrary.Regression.Auto.RegressionPointsExclusionCalculator",true);
   var method=type.GetMethod("Calculate");
   var pars=method.GetParameters();
   var result=method.Invoke(Activator.CreateInstance(type),new object[] {new double[] {1,2,3,4,5},new double[] {2,4,6,8,10},Enum.ToObject(pars[2].ParameterType,0),Enum.ToObject(pars[3].ParameterType,0),options});
   Console.WriteLine("Automatic exclusion: "+result.GetType().GetProperty("ValidRegression").GetValue(result,null));
  } catch (Exception e) { Console.WriteLine("Automatic exclusion: "+e.GetBaseException()); }
  try {
   var sf=Assembly.LoadFrom(paths["Clearcore2.SignalProcessing"]);
   var math=Assembly.LoadFrom(paths["Clearcore2.MathDataClasses"]);
   var settingsType=math.GetType("Clearcore2.MathDataClasses.SFIntegrationParameters",true);
   object settings=Activator.CreateInstance(settingsType);
   foreach (string field in new string[] {"ExpectedRT","RTHalfWindowInMins","ConfidenceThreshold"}) settingsType.GetProperty(field).SetValue(settings,field == "ExpectedRT" ? 1.0 : 0.5,null);
   settingsType.GetProperty("UseGlobalBaseline").SetValue(settings,true,null);
   settingsType.GetProperty("DebugString").SetValue(settings,"",null);
   double[] x=new double[201],y=new double[201];
   for (int i=0;i<201;i++) {x[i]=i/100.0;y[i]=10+1000*Math.Exp(-.5*Math.Pow((x[i]-1)/.1,2));}
   var type=sf.GetType("Clearcore2.SignalProcessing.SFChromatographicIntegrationModule",true);
   var method=type.GetMethod("GeneratePeakModel", new Type[] {typeof(double[]),typeof(double[]),typeof(double),settingsType,typeof(bool)});
   object model=method.Invoke(null,new object[] {x,y,.1,settings,false});
   Console.WriteLine("SignalFinder model: "+(model == null ? "no model" : model.GetType().FullName));
  } catch (Exception e) { Console.WriteLine("SignalFinder model: "+e.GetBaseException()); }
  return 0;
 }
}
