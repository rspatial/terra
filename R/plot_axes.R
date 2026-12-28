
zebra <- function(cex=1, x=NULL, y=NULL, width=NULL, col=c("black", "white")) {

	clip <- get.clip()
	axs <- unlist(clip)[1:4]
	if (is.null(width)) {
		width <- rep(min(axs[2]-axs[1], axs[4]-axs[3]) / 100, 2) * cex
		if (clip$geo) {
			asp <- 1/cos((mean(axs[3:4]) * pi)/180)
			width[2] <- width[2] / asp
		} 
	} else {
		width <- rep(width, length.out=2)
	}
	
	if (is.null(x)) {
		x <- g.grid.at(1L, NULL, axp=graphics::par("xaxp"), usr2=graphics::par("usr")[1:2])
		#x = graphics::.grid.at(1L, NULL, log=FALSE, equilogs=TRUE, axp=par("xaxp"), usr2=par("usr")[1:2])
	} 
	if (is.null(y)) {
		y <- g.grid.at(2L, NULL, axp=graphics::par("yaxp"), usr2=graphics::par("usr")[3:4])
		#y = graphics:::.grid.at(2L, NULL, log=FALSE, equilogs=TRUE, axp=par("yaxp"), usr2=par("usr")[1:2])
	}
	
	x <- sort(unique(c(axs[1:2], x)))
	x <- x[x >= axs[1] & x <= axs[2]]
	y <- sort(unique(c(axs[3:4], y)))
	y <- y[y >= axs[3] & y <= axs[4]]
	
	v1 <- vect(lapply(1:(length(y)-1), function(i) {
			as.polygons(ext(axs[1], axs[1]+width[1], y[i], y[i+1]))
		}))
	v1$col <- rep(col, length.out=nrow(v1))
	v2 <- shift(v1, axs[2]-axs[1]-width[1], 0)
	
	h1 <- vect(lapply(1:(length(x)-1), function(i) {
			as.polygons(ext(x[i], x[i+1], axs[3], axs[3]+width[2]))
		}))
		
	h1$col <- rep(col, length.out=nrow(h1))
	h2 <- shift(h1, 0, axs[4]-axs[3]-width[2])
	
	z <- rbind(v1, v2, h1, h2)
	polys(z, col=z$col, border=NA, xpd=TRUE)
	e <- c(axs[1] + width[1], axs[2] - width[1], axs[3] + width[2], axs[4] - width[2])
	lines(ext(e), xpd=TRUE)
	lines(ext(axs), xpd=TRUE)
	try(set.clip(e, clip$geo))
}


retro_labels <- function(x, lat=TRUE) {
	if ((is.null(x)) || (!is.numeric(x))) {
		return(x)
	}

	# Determine the hemisphere from the sign of the input, do not use floor directly
	if (lat) {
		h <- c("S", "", "N")[sign(x) + 2]
		a <- abs(x)
	} else {
		# Wrap longitude to (-180, 180]; display 180 (not -180).
		w <- ((x + 180) %% 360) - 180
		w[w == -180] <- 180
		h <- c("W", "", "E")[sign(w) + 2]
		h[abs(w) == 180] <- ""
		a <- abs(w)
	}

	# round first, to avoid labels with 60 minutes or 60 seconds
	if ((length(x) > 1) && (min(abs(diff(x))) <= 1/120)) {
		s <- round(3600 * a)
	} else {
		s <- 60 * round(60 * a)
	}
	d <- s %/% 3600
	m <- (s %% 3600) %/% 60
	s <- s %% 60

	i <- (s == 0) & (m == 0)
	j <- (s == 0) & (m != 0)

	m <- formatC(m, width=2, flag="0")
	s <- formatC(s, width=2, flag="0")
	r <- paste0(d, "\u00B0" , m, "'", s, '"', h)
	r[i] <- paste0(d[i], "\u00B0" , h[i])
	r[j] <- paste0(d[j], "\u00B0" , m[j], "'", h[j])
	r
}


.plot.axes <- function(x) {

	if (x$clip) {
		usr <- x$lim
	} else {
		usr <- graphics::par("usr")
	}

	if (x$xlab != "") {
		posx <- usr[1] + diff(usr[1:2])/2
		text(posx, usr[3], x$xlab, pos=1, offset=x$axs$line.lab, cex=x$axs$cex.lab, xpd=TRUE)
	}
	if (x$ylab != "") {
		posy <- usr[3] + diff(usr[3:4])/2
		text(usr[1], posy, x$ylab, pos=2, offset=x$axs$line.lab, srt=90, cex=x$axs$cex.lab, xpd=TRUE)
	}
	

	if (!x$axes) {
		return(x)
	}

	if (is.null(x$axs$cex.axis)) {
		x$axs$cex.axis = 1
	}
	x$axs$cex.axis <- x$axs$cex.axis * 0.7
	
	if (is.null(x$axs$mgp)) {
		x$axs$mgp = c(2, .25, .3)
	}
	if (is.null(x$axs$tcl)) {
		x$axs$tcl <- -0.25
	}
	if ((!x$clip) & x$draw_grid) {
		x$axs$tck <- 1
		x$axs$mgp <- c(2, .15, .2)
	}

	xlab <- ylab <- NULL
	if (!is.null(x$axs$labels)) {
		xlab <- ylab <- x$axs$labels
		x$axs$labels <- NULL
	}
	if (!is.null(x$axs$xlabs)) {
		xlab <- x$axs$xlabs
		x$axs$xlabs <- NULL
	}
	if (!is.null(x$axs$ylabs)) {
		ylab <- x$axs$ylabs
		x$axs$ylabs <- NULL
	}
	
	xat <- yat <- NULL
	# na.omit(x$axs$at) breaks eva3dm
	if (!is.null(x$axs$at)) {
		xat <- yat <- (x$axs$at)
	}
	if (!is.null(x$axs$xat)) {
		xat <- (x$axs$xat)
		x$axs$xat <- NULL
	}
	if (!is.null(x$axs$yat)) {
		yat <- (x$axs$yat)
		x$axs$yat <- NULL
	}

	sides <- unique(x$axs$side)
	if (!is.null(sides)) sides <- round(sides)
	sides <- sides[sides > 0 & sides < 5]
	if (is.null(sides)) {
		x$axs$side <- sides <- 1:2
	}

	ticks <- x$axs$tick 
	if (is.null(ticks)) {
		x$axs$tick <- ticks <- sides
	}
	labs <- x$axs$lab
	if (is.null(labs)) {
		x$axs$lab <- labs <- sides
	}

	
	y <- x$axs
	retro <- isTRUE(y$retro) 
	if (retro && (!x$lonlat)) {
		warn("plot", "'retro' labels can only be used with lon/lat data")
		retro <- FALSE
	}
	y$retro <- y$lab <- y$tick <- NULL
	y$line <- NA
	y$outer <- FALSE
	y$line.lab <- NULL
	if (is.null(y$col)) y$col <- "gray"
	if (x$clip) {
		lnpts <- crds(as.points(ext(x$lim)))
		lnpts <- rbind(lnpts[4,], lnpts)
	} else {
		lnpts <- crds(as.points(ext(usr)))
		lnpts <- rbind(lnpts[4,], lnpts)
	}
	for (s in 1:4) {
		y$side <- s
		y$mgp <- x$axs$mgp
		y$labels <- NULL
		if (s %in% c(1,3)) {
			ur <- usr[2] - usr[1]
			edg <- c(usr[1]-10*ur, usr[2]+10*ur)
			if (is.null(xat)) {
				axt <- graphics::axTicks(s)
				y$at <- axt[axt >= usr[1] & axt <= usr[2]]
			} else {
				i <- (!is.na(xat)) & (xat >= usr[1]) & (xat <= usr[2])
				y$at <- xat[i]
				xlabi <- xlab[i]
			}
			if (is.null(xlab)) {
				y$labels <- if (retro) retro_labels(y$at, lat=FALSE) else y$at
			} else {
				y$labels <- if (is.null(xat)) xlab else xlabi
			}
			y$pos <- ifelse(s==1, usr[3], usr[4])

			if (x$clip && x$draw_grid && s == 1) {
				clp <- get.clip()
				if (!is.null(clp)) {
					for (i in seq_along(y$at)) {
						lines(rbind(c(y$at[i], clp[3]), c(y$at[i], clp[4])), col=y$col, lty=y$lty, lwd=y$lwd)
					}
				}
			}
		} else {
			ur <- usr[4] - usr[3]
			edg <- c(usr[3]-10*ur, usr[4]+10*ur)
			if (is.null(yat)) {
				axt <- graphics::axTicks(s)
				y$at <- axt[axt >= usr[3] & axt <= usr[4]]
			} else {
				i <- (!is.na(yat)) & (yat >= usr[3]) & (yat <= usr[4])
				y$at <- yat[i]
				ylabi <- ylab[i]
			}
			if (is.null(ylab)) {
				y$labels <- if (retro) retro_labels(y$at, lat=TRUE) else y$at
			} else {
				y$labels <- if (is.null(yat)) ylab else ylabi
			}
			y$pos <- ifelse(s==2, usr[1], usr[2])

			if (x$clip && x$draw_grid && s == 2) {
				clp <- get.clip()
				if (!is.null(clp)) {
					for (i in seq_along(y$at)) {
						lines(rbind(c(clp[1], y$at[i]), c(clp[2], y$at[i])), lty=y$lty, col=y$col, lwd=y$lwd)
					}
				}
			}
			y$mgp[2] <- y$mgp[3]
		}
		z <- y
		z$lwd <- 0

		if (s %in% labs) {			
			z$lwd.ticks <- 0
			do.call(graphics::axis, z)
		}
		z$labels <- FALSE
		if (s %in% ticks) {
			z$lwd <- 0
			z$lwd.ticks <- y$lwd.ticks
			if (is.null(z$lwd.ticks)) z$lwd.ticks <- 1
			do.call(graphics::axis, z)
		}
		if (s %in% sides) {
			lin <- lnpts[s:(s+1), ]
			if (is.null(y$lty)) {
				lty <- 1
			} else {
				lty <- y$lty
			}
			lines(lin, lwd=y$lwd, lty=lty, col=y$col)
		
			#d <- diff(edg) * 10
			#z$at <- edg + c(-d, d)
			#z$lwd.ticks <- 0
			#z$lwd <- y$lwd
			#do.call(graphics::axis, z)
		} 
	}
	
	x$axs$xat <- xat 
	x$axs$yat <- yat
	x
}


