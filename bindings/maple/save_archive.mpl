# Saves the package Clothoids to a Maple archive, run by the build:
#   CLOTHOIDS_MAPLE_PACKAGE=<path of Clothoids.mpl> \
#   CLOTHOIDS_MAPLE_ARCHIVE=<path of the .mla> maple -q save_archive.mpl
# The paths go through the environment: the maple launcher script drops the
# quotes of the -c arguments.

clothoids_source  := cat("", getenv("CLOTHOIDS_MAPLE_PACKAGE")):
clothoids_archive := cat("", getenv("CLOTHOIDS_MAPLE_ARCHIVE")):
read clothoids_source:
if not type(Clothoids, `module`) then
  printf("cannot read the package %a\n", clothoids_source);
  `quit`(1)
end if:
if FileTools:-Exists(clothoids_archive) then
  FileTools:-Remove(clothoids_archive)
end if:
try
  LibraryTools:-Create(clothoids_archive);
  LibraryTools:-Save('Clothoids', clothoids_archive)
catch:
  printf("cannot save the archive %a: %s\n", clothoids_archive,
         StringTools:-FormatMessage(lastexception[2 .. -1]));
  `quit`(1)
end try:
`quit`(0):
