// Thin test adapter: all decoding, calibration and peak finding run in vendor DLLs.
using System;
using System.IO;
using System.Reflection;
using Clearcore2.Data.CommonInterfaces;
using Clearcore2.RawXYProcessing;

class ConstantStep : IGetStepSize
{
    readonly double step;
    public ConstantStep(double value) { step = value; }
    public bool ContinuumData { get { return true; } }
    public double GetStepSize(double x) { return step; }
    public double GetOriginalStepSize(double x) { return step; }
    public void GetBracketingXValuesUsingStep(double x, out double lo, out double hi, out double s)
    { lo = x; hi = x + step; s = step; }
}

class Oracle
{
    static string vendor;
    static System.Collections.Generic.Dictionary<string,string> aliases = new System.Collections.Generic.Dictionary<string,string>(StringComparer.OrdinalIgnoreCase);
    static System.Collections.Generic.HashSet<string> recorded = new System.Collections.Generic.HashSet<string>(StringComparer.OrdinalIgnoreCase);
    static Assembly Remember(Assembly assembly) {
        string name=assembly.GetName().Name;
        if (recorded.Add(name)) using (var sha=System.Security.Cryptography.SHA256.Create()) using (var file=File.OpenRead(assembly.Location)) {
            string digest=BitConverter.ToString(sha.ComputeHash(file)).Replace("-", "").ToLowerInvariant();
            Console.Error.WriteLine("PYX500R_ASSEMBLY " + name + " " + digest);
        }
        return assembly;
    }
    static Type Load(string assembly, string name) {
        string path=Path.Combine(vendor,assembly+".dll");
        return Remember(File.Exists(path) ? Assembly.LoadFrom(path) : Assembly.Load(new AssemblyName(assembly))).GetType(name,true);
    }
    static double[] ReadArray(BinaryReader input)
    {
        var values = new double[input.ReadInt32()];
        for (int i = 0; i < values.Length; i++) values[i] = input.ReadDouble();
        return values;
    }
    static void WritePoints(BinaryWriter output, double[] x, double[] y)
    {
        output.Write(x.Length);
        foreach (double value in x) output.Write(value);
        foreach (double value in y) output.Write(value);
    }
    static void Run(BinaryReader input, BinaryWriter output)
    {
        int mode = input.ReadByte();
        if (mode == 0)
        {
            int step = input.ReadInt32(), minBin = input.ReadInt32();
            byte[] stream = input.ReadBytes(input.ReadInt32());
            Type decoderType = Load("Clearcore2.Compression", "Clearcore2.Compression.DecompressionAlgorithmTof");
            Type pointsType = Load("Clearcore2.Domain.Acquisition", "Clearcore2.Domain.Acquisition.Internal.WiffXYPoints");
            object points = Activator.CreateInstance(pointsType, true);
            object decoder = Activator.CreateInstance(decoderType,
                BindingFlags.Instance | BindingFlags.Public | BindingFlags.NonPublic, null,
                new object[] {stream, 0L, stream.Length, step, null}, null);
            decoderType.GetMethod("GetPoints").Invoke(decoder, new object[] {points, minBin, int.MaxValue});
            object[] arrays = {null, null};
            pointsType.GetMethod("GetPoints").Invoke(points, arrays);
            WritePoints(output, (double[])arrays[0], (double[])arrays[1]);
        }
        else if (mode == 1)
        {
            double a = input.ReadDouble(), t0 = input.ReadDouble(), resolution = input.ReadDouble();
            double[] bins = ReadArray(input), masses = new double[bins.Length];
            Type type = Load("Sciex.FMan", "Sciex.FMan.DefaultTofCalibration");
            object calibration = Activator.CreateInstance(type, new object[] {a, t0, resolution});
            // Use the vendor's public conversion, rather than reproducing its equation.
            var convert = (Func<double, double>)Delegate.CreateDelegate(
                typeof(Func<double, double>), calibration, type.GetMethod("ConvertTimeToMass"));
            for (int i = 0; i < bins.Length; i++)
                masses[i] = convert(bins[i] * resolution);
            WritePoints(output, masses, bins);
        }
        else if (mode >= 2 && mode <= 5)
        {
            double step = input.ReadDouble(), percent = input.ReadDouble();
            bool baseline = input.ReadBoolean();
            IGetStepSize provider = new ConstantStep(step);
            if (input.ReadByte() == 1)
            {
                double a = input.ReadDouble(), t0 = input.ReadDouble(), resolution = input.ReadDouble();
                int bins = input.ReadInt32();
                provider = (IGetStepSize)Activator.CreateInstance(
                    Load("Sciex.FMan", "Sciex.FMan.DefaultTofCalibration"),
                    new object[] {a, t0, resolution, bins, 0});
            }
            double[] x = ReadArray(input), y = ReadArray(input);
            var finder = new SpectralPeakFinder(provider);
            finder.CentroidPercentage = percent;
            finder.AllowNonZeroBaselineY = baseline;
            finder.FindPeaks(new RawXYDataArray(x, y));
            if (mode == 3 || mode == 4)
            {
                var flags = BindingFlags.Instance | BindingFlags.NonPublic;
                var type = typeof(SpectralPeakFinder);
                var sx = (double[])type.GetField("fSmoothedX", flags).GetValue(finder);
                double[] sy;
                if (mode == 3)
                    sy = (double[])type.GetField("fSmoothedY", flags).GetValue(finder);
                else
                {
                    var indices = (int[])type.GetField("fSmoothedPeakIndices", flags).GetValue(finder);
                    sy = Array.ConvertAll(indices, value => (double)value);
                }
                WritePoints(output, sx, sy);
                return;
            }
            double[] cx, cy;
            finder.GetXYPeaks(out cx, out cy, mode == 5); // Explicit height or area output
            Array.Sort(cx, cy);
            WritePoints(output, cx, cy);
        }
        else if (mode == 10 || mode == 11)
        {
            double[] dwell = mode == 10 ? ReadArray(input) : null;
            int transitions = mode == 11 ? input.ReadInt32() : 0;
            bool zeros = mode == 11 && input.ReadBoolean();
            byte[] stream = input.ReadBytes(input.ReadInt32());
            Type type = Load("Clearcore2.Compression", "Clearcore2.Compression.DecompressionAlgorithm" + (mode == 10 ? "Quad" : "ZeroWidth"));
            Type pointsType = Load("Clearcore2.Domain.Acquisition", "Clearcore2.Domain.Acquisition.Internal.WiffXYPoints");
            object points = Activator.CreateInstance(pointsType, true);
            object[] args = mode == 10 ? (dwell.Length == 0 ? new object[] {stream} : new object[] {stream, dwell}) : new object[] {stream, transitions, zeros};
            object decoder = mode == 10 ? Activator.CreateInstance(type, BindingFlags.Instance | BindingFlags.Public | BindingFlags.NonPublic, null, args, null) : Activator.CreateInstance(type, true);
            if (mode == 10) type.GetMethod("GetPoints").Invoke(decoder, new object[] {points});
            else type.GetMethod("GetPoints", new Type[] {typeof(byte[]), typeof(int), pointsType, typeof(bool)}).Invoke(decoder, new object[] {stream, transitions, points, zeros});
            object[] arrays = {null, null};
            pointsType.GetMethod("GetPoints").Invoke(points, arrays);
            WritePoints(output, (double[])arrays[0], (double[])arrays[1]);
        }
        else if (mode >= 20 && mode <= 24)
        {
            double parameter = input.ReadDouble();
            bool option = input.ReadBoolean();
            int derivative = input.ReadInt32(), degree = input.ReadInt32();
            double[] x = ReadArray(input), y = ReadArray(input), result;
            if (mode == 24) {
                double[] fx, fy;
                AddZeros.AddSomeMissingZeros(new RawXYDataArray(x,y), new ConstantStep(parameter), derivative, true, true, out fx, out fy);
                WritePoints(output,fx,fy); return;
            }
            if (mode == 20) result = GaussianSmooth.Smooth(y, parameter, option);
            else if (mode == 21) result = SavitzkyGolay.Calculate(y, (int)parameter, derivative, degree);
            else if (mode == 22) result = SimpleDataProcessing.BaselineSubtract(new RawXYDataArray(x, y), parameter, option);
            else { SimpleDataProcessing.ThresholdData(new RawXYDataArray(x, y), parameter, out x, out y); WritePoints(output, x, y); return; }
            WritePoints(output, x, result);
        }
        else if (mode == 30)
        {
            int kind = input.ReadInt32(), weighting = input.ReadInt32();
            double[] x = ReadArray(input), y = ReadArray(input), probes = ReadArray(input);
            var regression = new Clearcore2.RawXYProcessing.Regression.RegressionManager(
                (Clearcore2.RawXYProcessing.Regression.RegressionType)kind,
                (Clearcore2.RawXYProcessing.Regression.WeightingType)weighting);
            regression.Calculate(x, y, false);
            double[] predicted = new double[probes.Length], inverse = new double[probes.Length];
            for (int i = 0; i < probes.Length; i++) {
                predicted[i] = regression.GetYValue(probes[i]);
                inverse[i] = regression.FindXValue(predicted[i], false);
            }
            WritePoints(output, predicted, inverse);
        }
        else if (mode == 31 || mode == 32)
        {
            double a = input.ReadDouble(), b = input.ReadDouble(), c = input.ReadDouble(), d = input.ReadDouble();
            int minWidth = input.ReadInt32(), version = input.ReadInt32();
            double[] x = ReadArray(input), y = ReadArray(input);
            RawPeakFinder finder = mode == 31 ? (RawPeakFinder)new ManualPeakFinder(a, b, c, d, ManualFinderVersionEnum.kVersion1)
                : new MQLPeakFinder(a, b, (int)c, minWidth, (MQLVersionEnum)version);
            finder.FindPeaks(new RawXYDataArray(x,y));
            double[] values = new double[finder.NumPeaks * 11];
            for (int i = 0; i < finder.NumPeaks; i++) {
                PeakClass p = finder.GetPeak(i);
                double[] fields = {p.xValue, p.area, p.height, p.startX, p.startY, p.endX, p.endY, p.apexX, p.apexY, p.startXHalfHeight, p.endXHalfHeight};
                Array.Copy(fields, 0, values, i * 11, 11);
            }
            WritePoints(output, values, values);
        }
        else if (mode == 12)
        {
            int step = input.ReadInt32(), threshold = input.ReadInt32();
            double[] x = ReadArray(input), y = ReadArray(input);
            Type pointType = Load("Clearcore2.Domain.Acquisition", "Clearcore2.Domain.Acquisition.Internal.TofDataPoint");
            Type listType = typeof(System.Collections.Generic.List<>).MakeGenericType(pointType);
            var points = (System.Collections.IList)Activator.CreateInstance(listType);
            for (int i = 0; i < x.Length; i++) points.Add(Activator.CreateInstance(pointType, new object[] {(int)x[i], (int)y[i]}));
            Type compressor = Load("Clearcore2.Compression", "Clearcore2.Compression.CompressionAlgorithmTof");
            byte[] bytes = (byte[])compressor.GetMethod("Compress").Invoke(null,new object[] {points,step,threshold,null});
            double[] values = bytes == null ? new double[0] : Array.ConvertAll(bytes,v => (double)v);
            WritePoints(output,values,values);
        }
        else if (mode == 13)
        {
            double slope = input.ReadDouble(), delay = input.ReadDouble(), resolution = input.ReadDouble();
            double[] masses = ReadArray(input), bins = new double[masses.Length];
            Type compressor = Load("Clearcore2.Compression", "Clearcore2.Compression.CompressionAlgorithmTof");
            for (int i = 0; i < masses.Length; i++) bins[i] = (int)compressor.GetMethod("MassToTime").Invoke(null,new object[] {masses[i],slope,delay,resolution});
            WritePoints(output,bins,bins);
        }
        else if (mode == 40)
        {
            int kind = input.ReadInt32(), weighting = input.ReadInt32(), max = input.ReadInt32();
            double accuracy = input.ReadDouble(), correlation = input.ReadDouble(), confidence = input.ReadDouble();
            bool onlyStatistical = input.ReadBoolean();
            double[] x = ReadArray(input), y = ReadArray(input);
            var calculator = new Clearcore2.RawXYProcessing.Regression.OutlierCalculator();
            calculator.RegressionType = (Clearcore2.RawXYProcessing.Regression.RegressionType)kind;
            calculator.WeightingType = (Clearcore2.RawXYProcessing.Regression.WeightingType)weighting;
            calculator.RequiredAccuracy = accuracy; calculator.MinimumCorrelation = correlation;
            calculator.ConfidenceLevel = confidence; calculator.OnlyRemoveStatisticalOutliers = onlyStatistical;
            var result = calculator.Calculate(x,y,max);
            var status = new double[x.Length+1]; var mask = new double[x.Length+1];
            status[0] = result == null ? 0 : 1;
            mask[0] = result == null ? double.NaN : result.SignedAccuracyError;
            for (int i=0; i<x.Length; i++) { status[i+1]=i; mask[i+1]=result != null && result.IsPointIncluded(i) ? 1 : 0; }
            WritePoints(output,status,mask);
        }
        else if (mode == 41)
        {
            int kind = input.ReadInt32(), weighting = input.ReadInt32();
            double[] settings = ReadArray(input), x = ReadArray(input), y = ReadArray(input);
            Type optionsType=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Regression.Auto.RegressionOptions");
            object options=Activator.CreateInstance(optionsType);
            string[] names={"MinimumCorrelation","MaximumAccuracyErrorForFirstLevel","MaximumAccuracyErrorForHigherLevels","MaximumCVForFirstLevel","MaximumCVForHigherLevels","MaximumTotalOutliers","MaxOutliersAtOneLevel","AllowAdditionalOutliersOutsideRange","OnlyRemoveStatisticalOutliers","UseMultipleStartTest","AlwaysExpandInBothDirectionsTest"};
            for (int i=0; i<names.Length; i++) { var p=optionsType.GetProperty(names[i]); p.SetValue(options,Convert.ChangeType(settings[i],p.PropertyType),null); }
            Type type=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Regression.Auto.RegressionPointsExclusionCalculator");
            var method=type.GetMethod("Calculate"); var parameters=method.GetParameters();
            object result=method.Invoke(Activator.CreateInstance(type),new object[] {x,y,Enum.ToObject(parameters[2].ParameterType,kind),Enum.ToObject(parameters[3].ParameterType,weighting),options});
            string[] fields={"ValidRegression","NumInputLevels","StartUsedLevel","EndUsedLevel","StartUsedConcentration","EndUsedConcentration","NumOutliers"};
            var values=new double[x.Length+fields.Length]; var mask=new double[values.Length];
            for (int i=0;i<fields.Length;i++) values[i]=Convert.ToDouble(result.GetType().GetProperty(fields[i]).GetValue(result,null));
            var used=(bool[])result.GetType().GetProperty("UsedPoints").GetValue(result,null);
            for (int i=0;i<x.Length;i++) {values[i+fields.Length]=i; mask[i+fields.Length]=used[i]?1:0;}
            WritePoints(output,values,mask);
        }
        else if (mode == 45 || mode == 46 || mode == 47 || mode == 48)
        {
            int window=input.ReadInt32(); double noise=input.ReadDouble();
            bool both=input.ReadBoolean(), zeros=input.ReadBoolean();
            double[] y=ReadArray(input), result;
            if (mode == 45) {
                var type=Load("Clearcore2.NumericalCore","Clearcore2.NumericalCore.ConvolutionFilters");
                result=(double[])type.GetMethod("Smoothing",new Type[] {typeof(double[]),typeof(int),typeof(double[])}).Invoke(null,new object[] {y,window,null});
            } else if (mode == 48) {
                var type=Load("Clearcore2.NumericalCore","Clearcore2.NumericalCore.RelativeNoise");
                result=new double[] {(double)type.GetMethod("CalculateRelativeNoise").Invoke(null,new object[] {y,window})};
            } else {
                var type=Load("Clearcore2.SignalProcessing","Clearcore2.SignalProcessing.SignalAnalysis.Denoising");
                if (mode == 46) type.GetMethod("DenoiseData",new Type[] {typeof(double[]),typeof(double[]),typeof(int),typeof(double),typeof(bool),typeof(bool)}).Invoke(null,new object[] {y,new double[y.Length],window,noise,both,zeros});
                else type.GetMethod("NewDenoising").Invoke(null,new object[] {y,window,noise});
                result=y;
            }
            WritePoints(output,result,result);
        }
        else if (mode == 42) {
            double[] t=ReadArray(input),df=ReadArray(input),p=new double[t.Length];
            for (int i=0;i<t.Length;i++) p[i]=ProbabilityMath.GetPValue(t[i],df[i]);
            WritePoints(output,t,p);
        }
        else if (mode == 43) {
            double[] settings=ReadArray(input),kinds=ReadArray(input),weights=ReadArray(input),x=ReadArray(input),y=ReadArray(input);
            Type optionsType=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Regression.Auto.RegressionOptions");
            object options=Activator.CreateInstance(optionsType);
            string[] names={"MinimumCorrelation","MaximumAccuracyErrorForFirstLevel","MaximumAccuracyErrorForHigherLevels","MaximumCVForFirstLevel","MaximumCVForHigherLevels","MaximumTotalOutliers","MaxOutliersAtOneLevel","AllowAdditionalOutliersOutsideRange","OnlyRemoveStatisticalOutliers","UseMultipleStartTest","AlwaysExpandInBothDirectionsTest"};
            for (int i=0;i<names.Length;i++) {var p=optionsType.GetProperty(names[i]);p.SetValue(options,Convert.ChangeType(settings[i],p.PropertyType),null);}
            Type calculatorType=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Regression.Auto.RegressionPointsExclusionCalculator");
            object calculator=Activator.CreateInstance(calculatorType);
            var calculate=calculatorType.GetMethod("Calculate"); var pars=calculate.GetParameters();
            Type multiType=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Regression.Auto.MultiExclusionCalculator");
            object multi=System.Runtime.Serialization.FormatterServices.GetUninitializedObject(multiType);
            Type oneType=multiType.GetNestedType("OneRegression",BindingFlags.NonPublic);
            var list=(System.Collections.IList)Activator.CreateInstance(typeof(System.Collections.Generic.List<>).MakeGenericType(oneType));
            for (int i=0;i<kinds.Length;i++) {
                object kind=Enum.ToObject(pars[2].ParameterType,(int)kinds[i]), weight=Enum.ToObject(pars[3].ParameterType,(int)weights[i]);
                object one=Activator.CreateInstance(oneType,BindingFlags.Instance|BindingFlags.Public|BindingFlags.NonPublic,null,new object[] {kind,weight},null);
                list.Add(one);
                object result=calculate.Invoke(calculator,new object[] {x,y,kind,weight,options});
                oneType.GetField("Result").SetValue(one,result);
                bool perfect=(bool)multiType.GetMethod("IsPerfectRegression",BindingFlags.Instance|BindingFlags.NonPublic).Invoke(multi,new object[] {result});
                if (perfect) break;
            }
            object best=multiType.GetMethod("GetBestResult",BindingFlags.Instance|BindingFlags.NonPublic).Invoke(multi,new object[] {list});
            object rr=oneType.GetField("Result").GetValue(best);
            var used=(bool[])rr.GetType().GetProperty("UsedPoints").GetValue(rr,null);
            var values=new double[x.Length+3];var mask=new double[values.Length];
            values[0]=Convert.ToDouble(rr.GetType().GetProperty("ValidRegression").GetValue(rr,null));
            values[1]=Convert.ToDouble(oneType.GetField("Type").GetValue(best)); values[2]=Convert.ToDouble(oneType.GetField("Weighting").GetValue(best));
            for (int i=0;i<x.Length;i++) {values[i+3]=i;mask[i+3]=used[i]?1:0;}
            WritePoints(output,values,mask);
        }
        else if (mode == 44) {
            double[] settings=ReadArray(input), kinds=ReadArray(input), weights=ReadArray(input);
            Type type=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Regression.MultiAutoRegressionOptions");
            object options=Activator.CreateInstance(type);
            string[] names={"MinimumCorrelation","MaximumAccuracyErrorForFirstLevel","MaximumAccuracyErrorForHigherLevels","MaximumCVForFirstLevel","MaximumCVForHigherLevels","MaximumTotalOutliers","MaxOutliersAtOneLevel","AllowAdditionalOutliersOutsideRange","OnlyRemoveStatisticalOutliers","UseMultipleStartTest","AlwaysExpandInBothDirectionsTest"};
            for (int i=0;i<names.Length;i++) { var p=type.GetProperty(names[i]);p.SetValue(options,Convert.ChangeType(settings[i],p.PropertyType),null); }
            foreach (string field in new string[] {"RegressionTypes","WeightingTypes"}) {
                var p=type.GetProperty(field); Type element=p.PropertyType.GetElementType();
                var values=field == "RegressionTypes" ? kinds : weights; Array array=Array.CreateInstance(element,values.Length);
                for (int i=0;i<values.Length;i++) array.SetValue(Enum.ToObject(element,(int)values[i]),i);
                p.SetValue(options,array,null);
            }
            using (var stream=new MemoryStream()) {
                new System.Runtime.Serialization.Formatters.Binary.BinaryFormatter().Serialize(stream,options);
                var values=Array.ConvertAll(stream.ToArray(),v=>(double)v);WritePoints(output,values,values);
            }
        }
        else if (mode == 49) {
            int algorithm=input.ReadInt32();bool scale=input.ReadBoolean();
            double fraction=input.ReadDouble(), width=input.ReadDouble(), start=input.ReadDouble(), end=input.ReadDouble();
            double[] regionValues=ReadArray(input), x=ReadArray(input),y=ReadArray(input);
            var raw=new RawXYDataArray(x,y);
            var finder=new ManualPeakFinder(start,0,end,0,ManualFinderVersionEnum.kVersion1);
            finder.FindPeaks(raw);var peak=finder.GetPeak(0);
            Type qp=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Integration.QuantPeakClass");
            object quantPeak=Activator.CreateInstance(qp,new object[] {peak});
            Type noiseType=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.Integration.SignalToNoise");
            var calculate=noiseType.GetMethod("Calculate",BindingFlags.Public|BindingFlags.Static);
            Type regionType=Load("Clearcore2.QuantLibrary","Clearcore2.QuantLibrary.SignalToNoise.NoiseRegion");
            var regions=(System.Collections.IList)Activator.CreateInstance(typeof(System.Collections.Generic.List<>).MakeGenericType(regionType));
            for(int i=0;i<regionValues.Length;i+=2) regions.Add(Activator.CreateInstance(regionType,new object[] {regionValues[i],regionValues[i+1],false}));
            calculate.Invoke(null,new object[] {quantPeak,raw,fraction,width,Enum.ToObject(calculate.GetParameters()[4].ParameterType,algorithm),regions,scale});
            var result=new double[] {peak.noise};WritePoints(output,result,result);
        }
        else if (mode == 50) {
            double dwell=input.ReadDouble(), expected=input.ReadDouble(), half=input.ReadDouble();
            double[] x=ReadArray(input),y=ReadArray(input);
            Type settingsType=Load("Clearcore2.MathDataClasses","Clearcore2.MathDataClasses.SFIntegrationParameters");
            object settings=Activator.CreateInstance(settingsType);
            settingsType.GetProperty("ExpectedRT").SetValue(settings,expected,null);
            settingsType.GetProperty("RTHalfWindowInMins").SetValue(settings,half,null);
            settingsType.GetProperty("ConfidenceThreshold").SetValue(settings,.5,null);
            settingsType.GetProperty("UseGlobalBaseline").SetValue(settings,true,null);
            settingsType.GetProperty("DebugString").SetValue(settings,"",null);
            Type type=Load("Clearcore2.SignalProcessing","Clearcore2.SignalProcessing.SFChromatographicIntegrationModule");
            object model=type.GetMethod("GeneratePeakModel").Invoke(null,new object[] {x,y,dwell,settings,false});
            if (model == null) {WritePoints(output,new double[0],new double[0]);return;}
            Type helper=Load("Clearcore2.NumericalCore","Clearcore2.NumericalCore.DataSupporters.ThreeGModelHelper");
            var data=(System.Collections.Generic.List<double>)helper.GetMethod("GetData").Invoke(null,new object[] {model});
            var tracesX=new System.Collections.Generic.List<double[]> {x};
            var tracesY=new System.Collections.Generic.List<double[]> {y};
            var profiles=(System.Collections.IList)type.GetMethod("GeneratePeakProfile",BindingFlags.Public|BindingFlags.Static).Invoke(null,new object[] {model,tracesX,tracesY,dwell,settings,false});
            double[] status=new double[data.Count];status[0]=profiles == null ? 0 : profiles.Count;
            if (profiles != null && profiles.Count > 0 && profiles[0] != null) {
                object profile=profiles[0];Type pt=profile.GetType();status[1]=1;
                string[] fields={"NumberOfPeaks","SegmentStartIndex","SegmentStopIndex","IndexOfPeakProfileAtERT","GlobalFittingError","RelativeNoise"};
                for (int i=0;i<fields.Length;i++) status[i+2]=Convert.ToDouble(pt.GetProperty(fields[i]).GetValue(profile,null));
            }
            WritePoints(output,data.ToArray(),status);
        }
        else throw new ArgumentException("Unknown oracle operation: " + mode);
    }
    static int Main(string[] args)
    {
        try
        {
            vendor = Path.GetFullPath(args[0]);
            foreach (string file in Directory.GetFiles(args.Length > 1 ? args[1] : vendor,"*",SearchOption.AllDirectories)) {
                try {
                    var name = AssemblyName.GetAssemblyName(file);
                    if (!aliases.ContainsKey(name.Name)) aliases[name.Name] = file;
                } catch (BadImageFormatException) {} catch (FileLoadException) {}
            }
            AppDomain.CurrentDomain.AssemblyResolve += (sender, e) => {
                string path = Path.Combine(vendor, new AssemblyName(e.Name).Name + ".dll");
                if (File.Exists(path)) return Remember(Assembly.LoadFrom(path));
                return aliases.TryGetValue(new AssemblyName(e.Name).Name,out path) ? Remember(Assembly.LoadFrom(path)) : null;
            };
            using (var input = new BinaryReader(new BufferedStream(Console.OpenStandardInput(), 65536)))
            using (var output = new BinaryWriter(new BufferedStream(Console.OpenStandardOutput(), 65536)))
            {
                while (true)
                {
                    try { Run(input, output); output.Flush(); }
                    catch (EndOfStreamException) { break; }
                }
            }
            return 0;
        }
        catch (Exception e) { Console.Error.WriteLine(e); return 1; }
    }
}
