// Openhole as a Windows program: one window around the page in the app folder. Needs WebView2, which is part of Windows 11.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.IO.Pipes;
using System.Linq;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;
using System.Threading;
using System.Windows.Forms;
using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;
using Microsoft.Win32;

[assembly: AssemblyTitle("Openhole")]
[assembly: AssemblyProduct("Openhole")]
[assembly: AssemblyVersion("0.3.0.0")]

static class Program
{
    const string Name = "Openhole";
    [DllImport("user32.dll")] static extern bool SetProcessDpiAwarenessContext(IntPtr value);

    [STAThread]
    static void Main(string[] args)
    {
        string[] files = args.Where(File.Exists).Select(Path.GetFullPath).ToArray();
        bool first;
        using (var one = new Mutex(true, "Openhole.Window." + Environment.UserName, out first))
        {
            if (!first) { Hand(files); return; } // already open: give the files to that window
            try { SetProcessDpiAwarenessContext(new IntPtr(-4)); } catch (EntryPointNotFoundException) { }
            Application.EnableVisualStyles();
            Application.SetCompatibleTextRenderingDefault(false);
            var window = new MainWindow(files);
            var listen = new Thread(delegate() { Listen(window); }); listen.IsBackground = true; listen.Start();
            Application.Run(window);
        }
    }
    static string Pipe { get { return Name + "." + Environment.UserName; } }
    static void Hand(string[] files)
    {
        try { using (var p = new NamedPipeClientStream(".", Pipe, PipeDirection.Out)) { p.Connect(3000); byte[] b = Encoding.UTF8.GetBytes(string.Join("\n", files)); p.Write(b, 0, b.Length); } }
        catch (Exception e) { MessageBox.Show("Openhole is already open but did not answer.\n" + e.Message, Name); }
    }
    static void Listen(MainWindow window)
    {
        while (true)
        {
            try
            {
                using (var p = new NamedPipeServerStream(Pipe, PipeDirection.In))
                {
                    p.WaitForConnection();
                    string text = new StreamReader(p, Encoding.UTF8).ReadToEnd();
                    string[] files = text.Split(new[] { '\n' }, StringSplitOptions.RemoveEmptyEntries).Where(File.Exists).ToArray();
                    window.BeginInvoke(new Action(delegate { window.Raise(files); }));
                }
            }
            catch (Exception) { Thread.Sleep(500); }
        }
    }
}

class MainWindow : Form
{
    const string Host = "openhole.example"; // a reserved name: it never leaves this computer
    readonly WebView2 view = new WebView2();
    readonly string data = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "Openhole");
    List<string> waiting; bool ready;

    public MainWindow(string[] files)
    {
        waiting = new List<string>(files);
        Text = "Openhole"; BackColor = Color.FromArgb(29, 43, 69); MinimumSize = new Size(1060, 640);
        Icon = Icon.ExtractAssociatedIcon(Application.ExecutablePath);
        StartPosition = FormStartPosition.CenterScreen; Rectangle area = Screen.PrimaryScreen.WorkingArea;
        Size = new Size(Math.Min(area.Width, 1600), Math.Min(area.Height, 1000)); WindowState = FormWindowState.Maximized; Place();
        view.Dock = DockStyle.Fill; view.DefaultBackgroundColor = Color.White; Controls.Add(view);
        Load += delegate { Begin(); }; FormClosing += delegate { Remember(); };
    }

    async void Begin()
    {
        try
        {
            string app = Path.Combine(Path.GetDirectoryName(Application.ExecutablePath), "app");
            if (!File.Exists(Path.Combine(app, "index.html"))) throw new Exception("The app folder next to Openhole.exe is missing. Keep the whole folder together.");
            CoreWebView2Environment env = await CoreWebView2Environment.CreateAsync(null, data);
            await view.EnsureCoreWebView2Async(env);
            CoreWebView2 core = view.CoreWebView2; CoreWebView2Settings s = core.Settings;
            s.AreDevToolsEnabled = false; s.IsStatusBarEnabled = false; s.IsZoomControlEnabled = false; s.AreBrowserAcceleratorKeysEnabled = false; s.AreDefaultContextMenusEnabled = false; s.IsGeneralAutofillEnabled = false; s.IsPasswordAutosaveEnabled = false;
            core.SetVirtualHostNameToFolderMapping(Host, app, CoreWebView2HostResourceAccessKind.DenyCors);
            core.PermissionRequested += delegate(object o, CoreWebView2PermissionRequestedEventArgs e) { e.State = Own(e.Uri) && e.PermissionKind == CoreWebView2PermissionKind.FileReadWrite ? CoreWebView2PermissionState.Allow : Own(e.Uri) ? CoreWebView2PermissionState.Default : CoreWebView2PermissionState.Deny; e.Handled = true; };
            core.NavigationStarting += delegate(object o, CoreWebView2NavigationStartingEventArgs e) { if (!Own(e.Uri) && !e.Uri.StartsWith("about:") && !e.Uri.StartsWith("blob:")) { e.Cancel = true; Outside(e.Uri); } };
            core.NewWindowRequested += delegate(object o, CoreWebView2NewWindowRequestedEventArgs e) { e.Handled = true; Outside(e.Uri); };
            core.DocumentTitleChanged += delegate { Text = core.DocumentTitle; };
            core.ContainsFullScreenElementChanged += delegate { Full(core.ContainsFullScreenElement); };
            core.WebMessageReceived += delegate(object o, CoreWebView2WebMessageReceivedEventArgs e) { if (Own(e.Source)) Message(e.TryGetWebMessageAsString()); };
            core.Navigate("https://" + Host + "/index.html");
        }
        catch (WebView2RuntimeNotFoundException) { MessageBox.Show("Openhole needs the Microsoft Edge WebView2 Runtime. It is part of Windows 11. On Windows 10, install it from Microsoft first.", "Openhole"); Close(); }
        catch (Exception e) { MessageBox.Show("Openhole could not start.\n" + e.Message, "Openhole"); Close(); }
    }

    static bool Own(string uri) { return uri.StartsWith("https://" + Host + "/", StringComparison.OrdinalIgnoreCase) || uri.TrimEnd('/') == "https://" + Host; }
    static void Outside(string uri) { if (uri.StartsWith("https://") || uri.StartsWith("http://")) Process.Start(new ProcessStartInfo(uri) { UseShellExecute = true }); }

    void Message(string what)
    {
        if (what == "ready") { ready = true; Send(); }
        else if (what == "exit") Close();
        else if (what == "full") Full(FormBorderStyle != FormBorderStyle.None);
        else if (what == "associate") Associate();
    }
    /* The page gets a link it can read and save to, not only the content. */
    void Send()
    {
        if (!ready || waiting.Count == 0) return; var handles = new List<object>();
        foreach (string f in waiting) handles.Add(view.CoreWebView2.Environment.CreateWebFileSystemFileHandle(f, CoreWebView2FileSystemHandlePermission.ReadWrite));
        waiting.Clear(); view.CoreWebView2.PostWebMessageAsJson("\"open\"", handles);
    }
    public void Raise(string[] files) { if (WindowState == FormWindowState.Minimized) WindowState = FormWindowState.Normal; Activate(); waiting.AddRange(files); Send(); }

    FormWindowState before = FormWindowState.Normal;
    void Full(bool on)
    {
        if (on == (FormBorderStyle == FormBorderStyle.None)) return;
        if (on) { before = WindowState; WindowState = FormWindowState.Normal; FormBorderStyle = FormBorderStyle.None; WindowState = FormWindowState.Maximized; }
        else { FormBorderStyle = FormBorderStyle.Sizable; WindowState = FormWindowState.Normal; WindowState = before; }
    }

    /* Double-click on a .openhole file. Only for this user, and only after asking. */
    void Associate()
    {
        if (MessageBox.Show("Open .openhole files with this program when you double-click them?\n\nThis is set for your Windows account only. If you move the Openhole folder, do this again.", "Openhole", MessageBoxButtons.OKCancel) != DialogResult.OK) return;
        string exe = Application.ExecutablePath;
        using (RegistryKey k = Registry.CurrentUser.CreateSubKey(@"Software\Classes\.openhole")) k.SetValue("", "Openhole.Project");
        using (RegistryKey k = Registry.CurrentUser.CreateSubKey(@"Software\Classes\Openhole.Project")) k.SetValue("", "Openhole project");
        using (RegistryKey k = Registry.CurrentUser.CreateSubKey(@"Software\Classes\Openhole.Project\DefaultIcon")) k.SetValue("", "\"" + exe + "\",0");
        using (RegistryKey k = Registry.CurrentUser.CreateSubKey(@"Software\Classes\Openhole.Project\shell\open\command")) k.SetValue("", "\"" + exe + "\" \"%1\"");
        SHChangeNotify(0x08000000, 0, IntPtr.Zero, IntPtr.Zero);
    }
    [DllImport("shell32.dll")] static extern void SHChangeNotify(int what, int flags, IntPtr a, IntPtr b);

    string PlaceFile { get { return Path.Combine(data, "window.txt"); } }
    void Remember()
    {
        try { Rectangle r = WindowState == FormWindowState.Normal ? Bounds : RestoreBounds; Directory.CreateDirectory(data); File.WriteAllText(PlaceFile, string.Join(" ", new[] { r.X, r.Y, r.Width, r.Height, WindowState == FormWindowState.Maximized ? 1 : 0 })); } catch (IOException) { }
    }
    void Place()
    {
        try
        {
            int[] v = File.ReadAllText(PlaceFile).Split(' ').Select(int.Parse).ToArray(); var r = new Rectangle(v[0], v[1], v[2], v[3]);
            if (!Screen.AllScreens.Any(delegate(Screen s) { Rectangle i = Rectangle.Intersect(s.WorkingArea, r); return i.Width > 200 && i.Height > 100; })) return; // that screen is gone
            WindowState = FormWindowState.Normal; StartPosition = FormStartPosition.Manual; Bounds = r; if (v[4] == 1) WindowState = FormWindowState.Maximized;
        }
        catch (Exception) { }
    }
}
