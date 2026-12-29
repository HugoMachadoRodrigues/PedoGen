# Mineral counts, total elements and X-ray diffraction of the regional KSSL
# pedons (dev/output/m5r_data.rds), from the laboratory tables served by USDA
# Soil Data Access. Writes dev/output/kssl_minerals.rds: a list of one data
# frame per table, all columns as text, without the columns that are empty.
# Usage (from the package root):
#   Rscript dev/m5r_minerals_download.R
d <- readRDS("dev/output/m5r_data.rds")
query <- function(sql) {
  r <- httr::POST("https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest", body = list(query = sql, format = "JSON+COLUMNNAME"),
                  encode = "form", httr::timeout(120))
  httr::stop_for_status(r)
  x <- jsonlite::fromJSON(httr::content(r, "text", encoding = "UTF-8"))$Table
  if (is.null(x)) return(NULL)
  out <- as.data.frame(x[-1, , drop = FALSE], stringsAsFactors = FALSE)
  stats::setNames(out, x[1, ])
}
TABLES <- c(grains = "lab_mineralogy_glass_count", elements = "lab_major_and_trace_elements_and_oxides", xray = "lab_xray_and_thermal")
keys <- split(d$pedons$pedon_key, ceiling(seq_len(nrow(d$pedons)) / 300))
out <- lapply(TABLES, function(t) {
  x <- do.call(rbind, lapply(keys, function(k) {
    query(sprintf("select l.pedon_key, l.layer_key, l.hzn_top, l.hzn_bot, m.* from %s m join lab_layer l on l.labsampnum = m.labsampnum where l.pedon_key in (%s)",
                  t, paste(k, collapse = ",")))
  }))
  rownames(x) <- NULL
  x[, colSums(!is.na(x)) > 0]
})
saveRDS(out, "dev/output/kssl_minerals.rds")
for (a in names(out)) cat(TABLES[[a]], ":", nrow(out[[a]]), "rows,", length(unique(out[[a]]$pedon_key)), "pedons,", ncol(out[[a]]), "columns\n")
