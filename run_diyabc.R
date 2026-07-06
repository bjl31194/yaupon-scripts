devtools::install_github(
  "diyabc/diyabcGUI",
  subdir = "R-pkg"
)
library(diyabcGUI)
diyabcGUI::dl_all_latest_bin()
diyabcGUI::diyabc()
