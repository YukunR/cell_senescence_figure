source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(integration_dir, "fig10d_data.R"))

sheet <- "Fig10D_Candidate_STRING"
old <- readxl::read_xlsx(plot_book, sheet = sheet)
nodes <- read_integration("Fig10D_STRING_nodes.tsv")
edges <- read_integration("Fig10D_STRING_edges.tsv")
columns <- c("Accession", "GeneName", "Class")
old_nodes <- subset(old, Series == "Node")[columns]
stopifnot(identical(as.data.frame(old_nodes[match(nodes$Accession, old_nodes$Accession), ]),
                   nodes[columns]))

plot_data <- fig10d_plot_data(nodes, edges)
book <- openxlsx::loadWorkbook(plot_book)
openxlsx::deleteData(book, sheet, cols = seq_len(ncol(old)), rows = seq_len(nrow(old) + 1L),
                     gridExpand = TRUE)
openxlsx::writeData(book, sheet, plot_data)
openxlsx::saveWorkbook(book, plot_book, overwrite = TRUE)
message("Updated Fig. 10D: ", nrow(nodes), " proteins, ", nrow(edges), " associations.")
