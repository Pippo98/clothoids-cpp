# Builds the help database of the package from its text pages, run by the build:
#   CLOTHOIDS_MAPLE_HELP_SOURCE=<folder of the pages> \
#   CLOTHOIDS_MAPLE_HELP_DATABASE=<path of the .help> maple -q make_help.mpl
# Clothoids.txt is the overview, topic Clothoids; <name>.txt is the page of the
# command <name>, topic Clothoids/<name> (?Clothoids,<name>), alias <name>.

clothoids_pages    := cat("", getenv("CLOTHOIDS_MAPLE_HELP_SOURCE")):
clothoids_database := cat("", getenv("CLOTHOIDS_MAPLE_HELP_DATABASE")):
if FileTools:-Exists(clothoids_database) then
  FileTools:-Remove(clothoids_database)
end if:
try
  for clothoids_page in sort(FileTools:-ListDirectory(clothoids_pages,
                                                      'returnonly' = "*.txt")) do
    clothoids_name := clothoids_page[1 .. -5];
    if clothoids_name = "Clothoids" then
      makehelp("Clothoids", cat(clothoids_pages, "/", clothoids_page),
               clothoids_database, 'browser' = ["Clothoids/Overview"],
               'showhelp' = false)
    else
      makehelp(cat("Clothoids/", clothoids_name),
               cat(clothoids_pages, "/", clothoids_page), clothoids_database,
               'aliases' = [clothoids_name],
               'browser' = [cat("Clothoids/", clothoids_name)],
               'showhelp' = false)
    end if
  end do
catch:
  printf("cannot build the help database %a: %s\n", clothoids_database,
         StringTools:-FormatMessage(lastexception[2 .. -1]));
  `quit`(1)
end try:
`quit`(0):
