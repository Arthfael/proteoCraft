# Close Cytoscape:
try({
  RCy3::closeSession(save.before.closing = FALSE)
  cmd <- paste0("taskkill/im \"", sub(".+/", "", CytoScExe), "\" /f")
  #cat(cmd)
  shell(cmd)
}, silent = TRUE)
