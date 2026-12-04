#ifndef DistDir
  #define DistDir "dist\PhyloTree"
#endif

[Setup]
AppId={{8F3B9C1A-4E2D-4C8A-9B7F-1A2B3C4D5E6F}
AppName=PhyloTree
AppVersion=1.0.0
AppPublisher=Tafsirul22
AppPublisherURL=https://github.com/Tafsirul22/PhyloTree
DefaultDirName={autopf}\PhyloTree
DefaultGroupName=PhyloTree
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
LicenseFile=LICENSE
SetupIconFile=assets\phylotree.ico
UninstallDisplayIcon={app}\PhyloTree.exe
OutputDir=installer_out
OutputBaseFilename=PhyloTree-Setup
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "{#DistDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "assets\*"; DestDir: "{app}\assets"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "examples\*"; DestDir: "{app}\examples"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "README.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "LICENSE"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{group}\PhyloTree"; Filename: "{app}\PhyloTree.exe"; IconFilename: "{app}\PhyloTree.exe"
Name: "{group}\Examples Folder"; Filename: "{app}\examples"
Name: "{group}\{cm:UninstallProgram,PhyloTree}"; Filename: "{uninstallexe}"
Name: "{autodesktop}\PhyloTree"; Filename: "{app}\PhyloTree.exe"; IconFilename: "{app}\PhyloTree.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\PhyloTree.exe"; Description: "{cm:LaunchProgram,PhyloTree}"; Flags: nowait postinstall skipifsilent
