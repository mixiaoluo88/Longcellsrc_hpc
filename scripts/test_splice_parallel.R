#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Longcellsrc))

# 基本一致性：len > 0 分支（存在中间剪接位点）
iso <- c("s1|m1,m2,m3|s2",
         "a|b|c",
         "x|y,z|t",
         "s1|s2",
         "p|q,r|s",
         "u|v|w")
r1 <- splice_site_table_cpp(iso, split="|", sep=",", splice_site_thresh=1)
r2 <- splice_site_table_cpp_parallel(iso, split="|", sep=",", splice_site_thresh=1, cores=2)
if (!identical(r1, r2)) {
  stop("Mismatch for thresh=1 (len > 0 branch)")
}

# 一致性：len == 0 分支（无中间剪接位点）
iso2 <- c("s1|s2", "a|b", "x|y", "m|n")
r3 <- splice_site_table_cpp(iso2, split="|", sep=",", splice_site_thresh=1000)
r4 <- splice_site_table_cpp_parallel(iso2, split="|", sep=",", splice_site_thresh=1000, cores=2)
if (!identical(r3, r4)) {
  stop("Mismatch for len == 0 branch")
}

cat("Consistency OK\n")
