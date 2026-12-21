# Two trees on a 5 x 6 grid (cell size 10). The first is the Y-shaped network
# of make_y_network() with the nodes A, B, C, D, E in the cells 2, 4, 9, 15, 21.
# The second is a path F, G, H in the cells 6, 12, 18. Nodes are in the order of
# their cells: A, B, F, C, G, D, H, E.
make_two_trees <- function() {
  s <- make_y_network()
  s$IXgrid <- c(2L, 4L, 6L, 9L, 12L, 15L, 18L, 21L)
  s$source <- c(0L, 1L, 2L, 4L, 3L, 5L)
  s$target <- c(3L, 3L, 4L, 6L, 5L, 7L)
  s
}

edge_keys <- function(L) {
  # Edges of the streams as cell number pairs
  unlist(lapply(L, function(x) {
    paste(x$IXgrid[x$source + 1L], x$IXgrid[x$target + 1L])
  }))
}

test_that("outlets split the network into its trees", {
  s <- make_two_trees()
  L <- STREAMobj2list(s)
  expect_length(L, 2)
  # sorted by outlet: H (node 7) comes before E (node 8)
  expect_equal(L[[1]]$IXgrid, c(6L, 12L, 18L))
  expect_equal(L[[2]]$IXgrid, c(2L, 4L, 9L, 15L, 21L))
  expect_equal(attr(L, "nodes"), list(c(3L, 5L, 7L), c(1L, 2L, 4L, 6L, 8L)))
  expect_equal(L[[1]]$source, c(0L, 1L))
  expect_equal(L[[1]]$target, c(1L, 2L))
  expect_s3_class(L[[2]], "STREAMobj")
  expect_equal(L[[2]]$cellsize, 10)
  # the largest tree
  L1 <- STREAMobj2list(s, n = 1)
  expect_length(L1, 1)
  expect_equal(L1[[1]]$IXgrid, c(2L, 4L, 9L, 15L, 21L))
  # n larger than the number of trees returns all of them, largest first
  L5 <- STREAMobj2list(s, "outlets", n = 5)
  expect_length(L5, 2)
  expect_equal(L5[[1]]$IXgrid, c(2L, 4L, 9L, 15L, 21L))
})

test_that("channelheads give one stream per channelhead", {
  L <- STREAMobj2list(make_y_network(), "channelheads")
  expect_length(L, 2)
  expect_equal(L[[1]]$IXgrid, c(2L, 9L, 15L, 21L))
  expect_equal(L[[2]]$IXgrid, c(4L, 9L, 15L, 21L))
  expect_equal(attr(L, "nodes"), list(c(1L, 3L, 4L, 5L), c(2L, 3L, 4L, 5L)))
  expect_equal(L[[1]]$source, 0:2)
  expect_equal(L[[1]]$target, 1:3)
})

test_that("tributaries give the trunk and its tributaries with their order", {
  L <- STREAMobj2list(make_y_network(), "tributaries")
  expect_length(L, 2)
  expect_equal(attr(L, "order"), c(1L, 2L))
  expect_equal(L[[1]]$IXgrid, c(2L, 9L, 15L, 21L))
  # the tributary includes the confluence
  expect_equal(L[[2]]$IXgrid, c(4L, 9L))
  expect_equal(attr(L, "nodes"), list(c(1L, 3L, 4L, 5L), c(2L, 3L)))
  # two trees: the trunks have the order one
  L2 <- STREAMobj2list(make_two_trees(), "tributaries")
  expect_equal(attr(L2, "order"), c(1L, 1L, 2L))
})

test_that("segments are cut at confluences and at the segment length", {
  s <- make_y_network()
  L <- STREAMobj2list(s, "segments")
  expect_length(L, 3)
  expect_equal(lapply(L, `[[`, "IXgrid"),
               list(c(2L, 9L), c(4L, 9L), c(9L, 15L, 21L)))
  # The distance from the outlet is 0, 10, 20 in E, D, C. A reach of 20
  # in three segments of 8 is cut in two pieces
  L8 <- STREAMobj2list(s, "segments", seglength = 8)
  expect_length(L8, 4)
  expect_equal(lapply(L8, `[[`, "IXgrid"),
               list(c(2L, 9L), c(4L, 9L), c(15L, 21L), c(9L, 15L)))
  # the cut reaches share their end nodes
  expect_equal(attr(L8, "nodes")[[4]], c(3L, 4L))
})

test_that("labels group the nodes", {
  s <- make_y_network()
  L <- STREAMobj2list(s, "labels", labels = c(1, 1, 2, 2, 2))
  expect_length(L, 2)
  expect_equal(L[[1]]$IXgrid, c(2L, 4L, 9L))
  expect_equal(L[[2]]$IXgrid, c(9L, 15L, 21L))
  expect_equal(attr(L, "labels"), c(1, 2))
  # missing labels are left out, a grid works as well
  L <- STREAMobj2list(s, "labels", labels = c(NA, NA, 2, 2, 2))
  expect_length(L, 1)
  expect_equal(L[[1]]$IXgrid, c(9L, 15L, 21L))
  r <- terra::rast(s$raster)
  terra::values(r) <- 0
  r[s$IXgrid[3:5]] <- 1
  L <- STREAMobj2list(s, "labels", labels = r)
  # cells with the label 0 are a group of their own
  expect_length(L, 2)
})

test_that("split cuts the network at the given locations", {
  s <- make_y_network()
  # at node D (cell 15)
  L <- STREAMobj2list(s, "split", at = 15)
  expect_length(L, 2)
  expect_equal(L[[1]]$IXgrid, c(2L, 4L, 9L, 15L))
  expect_equal(L[[2]]$IXgrid, c(15L, 21L))
  # by coordinates: the center of cell 15 is at x = 25, y = 25
  L2 <- STREAMobj2list(s, "split", at = cbind(25, 25))
  expect_equal(lapply(L2, `[[`, "IXgrid"), lapply(L, `[[`, "IXgrid"))
  # at the confluence
  # As in TopoToolbox, a location at a confluence does not split anything
  # because the channelheads upstream cannot start a stream of their own
  L3 <- STREAMobj2list(s, "split", at = 9)
  expect_length(L3, 1)
  expect_error(STREAMobj2list(s, "split", at = 1), "on the stream network")
  # A location at the outlet does not split the network
  L4 <- STREAMobj2list(s, "split", at = c(21, 15))
  expect_length(L4, 2)
})

test_that("arguments are checked", {
  s <- make_y_network()
  expect_error(STREAMobj2list(1), "STREAMobj")
  expect_error(STREAMobj2list(s, "bogus"), "should be one of")
  expect_error(STREAMobj2list(s, "channelheads", n = 2), "not used")
  expect_error(STREAMobj2list(s, "segments", n = 2), "not used")
  expect_error(STREAMobj2list(s, "labels"), "needs 'labels'")
  expect_error(STREAMobj2list(s, "split"), "needs 'at'")
  expect_error(STREAMobj2list(s, n = 0), "positive whole")
  expect_error(STREAMobj2list(s, "segments", seglength = -1), "positive")
  expect_error(STREAMobj2list(s, "labels", labels = 1:3), "one value per node")
})

test_that("a network without edges gives an empty list", {
  s <- make_y_network()
  s$source <- integer(0)
  s$target <- integer(0)
  expect_length(STREAMobj2list(s), 0)
})

test_that("the streams of a real network are consistent", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  s <- STREAMobj(FLOWobj(dem), threshold = 500)
  ne <- length(s$source)
  all_edges <- paste(s$IXgrid[s$source + 1L], s$IXgrid[s$target + 1L])
  n_heads <- sum(streampoi(s, "channelheads"))
  n_out <- sum(streampoi(s, "outlets"))

  # Trees, tributaries, segments, labels and splits partition the edges
  parts <- list(
    outlets = STREAMobj2list(s),
    tributaries = STREAMobj2list(s, "tributaries"),
    segments = STREAMobj2list(s, "segments", seglength = 300),
    labels = STREAMobj2list(s, "labels",
                            labels = streamorder(s)),
    split = STREAMobj2list(s, "split", at = s$IXgrid[seq(5, length(s$IXgrid), 40)])
  )
  for (nm in names(parts)) {
    keys <- edge_keys(parts[[nm]])
    expect_equal(sort(keys), sort(all_edges), info = nm)
    # nodes agree with the stream
    for (k in seq_along(parts[[nm]])[1:min(20, length(parts[[nm]]))]) {
      x <- parts[[nm]][[k]]
      expect_equal(x$IXgrid, s$IXgrid[attr(parts[[nm]], "nodes")[[k]]],
                   info = nm)
      # edges stay topologically sorted: no edge starts in a node that an
      # earlier edge does not end in, unless it is a channelhead of the part
      first_in <- match(seq_along(x$IXgrid) - 1L, x$target)
      first_out <- match(seq_along(x$IXgrid) - 1L, x$source)
      both <- !is.na(first_in) & !is.na(first_out)
      expect_true(all(first_in[both] < first_out[both]), info = nm)
    }
  }
  expect_length(parts$outlets, n_out)

  # one stream per channelhead, each from the channelhead to an outlet
  ch <- STREAMobj2list(s, "channelheads")
  expect_length(ch, n_heads)
  ok <- vapply(ch, function(x) {
    sum(streampoi(x, "channelheads")) == 1 && sum(streampoi(x, "outlets")) == 1 &&
      !any(streampoi(x, "confluences"))
  }, logical(1))
  expect_true(all(ok))

  # tributaries are paths, one for each channelhead, and the outlet of a
  # tributary of the order k is on a stream of the order k - 1
  tr <- parts$tributaries
  expect_length(tr, n_heads)
  ord <- attr(tr, "order")
  ok <- vapply(tr, function(x) !any(streampoi(x, "confluences")) &&
                 sum(streampoi(x, "channelheads")) == 1, logical(1))
  expect_true(all(ok))
  for (k in which(ord > 1)[1:30]) {
    out_cell <- tr[[k]]$IXgrid[streampoi(tr[[k]], "outlets")]
    on_parent <- vapply(tr[ord == ord[k] - 1], function(x) out_cell %in% x$IXgrid,
                        logical(1))
    expect_true(any(on_parent))
  }

  # segments are not longer than the segment length plus one cell step
  dist <- stream_distance(s, "from_outlet")
  seg <- parts$segments
  len <- vapply(seq_along(seg), function(k) {
    dd <- dist[attr(seg, "nodes")[[k]]]
    max(dd) - min(dd)
  }, numeric(1))
  expect_true(all(len <= 300 + 2 * s$cellsize))

  # the largest trees come first
  big <- STREAMobj2list(s, n = 3)
  nn <- vapply(big, function(x) length(x$IXgrid), numeric(1))
  expect_false(is.unsorted(rev(nn)))
  expect_equal(max(vapply(parts$outlets, function(x) length(x$IXgrid), 1)), nn[1])
})
