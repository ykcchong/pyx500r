// Metadata-only inventory: resolve SDK filenames by actual assembly identity.
using System;
using System.IO;
using System.Reflection;
using System.Collections.Generic;
using System.Security.Cryptography;
using System.Web.Script.Serialization;
class VendorInventory {
    static int Main(string[] args) {
        var records = new List<object>();
        foreach (string path in Directory.GetFiles(args[0], "*", SearchOption.AllDirectories)) {
            if (args.Length > 1 && Path.GetFullPath(path).StartsWith(Path.GetFullPath(args[1]) + Path.DirectorySeparatorChar, StringComparison.Ordinal)) continue;
            using (var file = File.OpenRead(path)) {
                if (file.ReadByte() != 'M' || file.ReadByte() != 'Z') continue;
            }
            try {
                var name = AssemblyName.GetAssemblyName(path);
                var refs = new List<object>();
                foreach (var reference in Assembly.ReflectionOnlyLoadFrom(path).GetReferencedAssemblies())
                    refs.Add(new { name = reference.Name, version = reference.Version.ToString() });
                string digest;
                using (var sha = SHA256.Create()) using (var file = File.OpenRead(path))
                    digest = BitConverter.ToString(sha.ComputeHash(file)).Replace("-", "").ToLowerInvariant();
                records.Add(new { name = name.Name, version = name.Version.ToString(), path = Path.GetFullPath(path), sha256 = digest, references = refs });
            } catch (BadImageFormatException) {} catch (FileLoadException) {}
        }
        var serializer = new JavaScriptSerializer();
        serializer.MaxJsonLength = int.MaxValue;
        Console.WriteLine(serializer.Serialize(records));
        return 0;
    }
}
