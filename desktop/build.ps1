# Makes dist\Openhole: Openhole.exe with everything it needs. Uses the C# compiler that is part of Windows.
param([string]$Out = (Join-Path $PSScriptRoot '..\dist\Openhole'))
$ErrorActionPreference = 'Stop'; $root = Split-Path $PSScriptRoot; $lib = Join-Path $PSScriptRoot 'lib'
if (-not (Test-Path "$lib\WebView2Loader.dll")) { throw 'desktop\lib is empty. Get the package Microsoft.Web.WebView2 from nuget.org and copy lib\net462\*.Core.dll, *.WinForms.dll and runtimes\win-x64\native\WebView2Loader.dll into it.' }
New-Item -ItemType Directory -Force $Out | Out-Null; $Out = (Resolve-Path $Out).Path
if (Test-Path "$Out\app") { Remove-Item -Recurse -Force "$Out\app" }; New-Item -ItemType Directory "$Out\app" | Out-Null
foreach ($x in 'index.html', 'style.css', 'js', 'examples', 'LICENSE', 'DATA_LICENSE.md') { Copy-Item -Recurse (Join-Path $root $x) "$Out\app" }
Copy-Item "$lib\*" $Out
$csc = "$env:WINDIR\Microsoft.NET\Framework64\v4.0.30319\csc.exe"
& $csc /nologo /target:winexe /platform:x64 /optimize "/out:$Out\Openhole.exe" "/win32icon:$PSScriptRoot\openhole.ico" "/r:$lib\Microsoft.Web.WebView2.Core.dll" "/r:$lib\Microsoft.Web.WebView2.WinForms.dll" /r:System.Windows.Forms.dll /r:System.Drawing.dll /r:System.Core.dll "$PSScriptRoot\Openhole.cs"
if ($LASTEXITCODE) { throw 'The compiler stopped.' }; "Made $Out\Openhole.exe"
