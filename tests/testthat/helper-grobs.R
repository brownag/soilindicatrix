grob_children <- function(g) {
  out <- list()
  if (!is.null(g$children)) out <- c(out, g$children)
  if (!is.null(g$grobs)) out <- c(out, g$grobs)
  Filter(Negate(is.null), out)
}

find_named_grob <- function(g, name) {
  if (is.null(g)) return(NULL)
  if (identical(g$name, name)) return(g)
  for (ch in grob_children(g)) {
    found <- find_named_grob(ch, name)
    if (!is.null(found)) return(found)
  }
  NULL
}

has_named_grob <- function(g, name) !is.null(find_named_grob(g, name))
