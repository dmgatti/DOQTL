create.Rdata.files = function(prob.files, cross = "DO") {
  print("Writing Rdata files.")
  for(i in 1:length(prob.files)) {
    if(i %% 100 == 0) {
        print(paste(i, "of", length(prob.files)))
    } # if(i %% 100 == 0)
    prsmth = read.delim(prob.files[i])
    prsmth = exp(as.matrix(prsmth))
    class(prsmth) = c("genoprobs", class(prsmth))
    attr(prsmth, "cross") = cross
    save(prsmth, file = sub("txt", "Rdata", prob.files[i]))
  } # for(i)
} # create.Rdata.files()
