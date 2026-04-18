#' @export
joint.bs = function (j, beta) {
  j$p = j$p + beta
  joint.normalized (j)
}

