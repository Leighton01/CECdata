library(readxl)
library(tidyverse)
library(webchem)
library(janitor)



# Ping to see if api works
ping_service(
  service = c("bcpc", "chebi", "chembl", "cs", "cs_web", "cir", "cts", "etox", "fn",
              "nist", "opsin", "pc", "srs", "wd"),
  apikey = NULL
)

# Import and Clean --------------------------------------------------------
# List of CEC chemicals extracted from google sheets db on Jun 8, 2026
# file contains chemical name, cas/edf, and label (sheet name)
file.path <- ("data/cec_list.xlsx")
raw <- read_excel(file.path)
clean <- raw