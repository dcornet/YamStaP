# Rebuild the atlas and comparison chart from the bundled micrographs and 10x fields.
# From the project root run Rscript docs/illustrate_shapes.R.
source("R/03_ClassifyShapes.R")
root <- "out/example/robust"
grains <- read.csv(file.path(root, "granules.csv"), na.strings = "")
g <- subset(grains, objective == "x10")
fields <- subset(read.csv(file.path(root, "fields.csv")), objective == "x10")
groups <- read.csv(file.path(root, "comparison_10x.csv"))
images <- read.csv("data/example/images.csv")
ink <- "#132D44"
muted <- "#476175"
teal <- "#007870"
grey <- "#DAE5EA"
chart <- function(name, height) {
  png(file.path("docs", name), width = 1960, height = height*2, res = 144, pointsize = 12,
      type = "cairo", bg = "white")
  par(mar = rep(0,4), xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
  plot.window(c(0, 980), c(0, height))
}
txt <- function(x,y,t,k=1,b=1,col=ink,a=0) text(x,y,t,cex=k,font=b,col=col,adj=c(a,.5))
atlas <- function() {
  chart("Shapes.png", 411)
  on.exit(dev.off())
  txt(22,386,"Four provisional shapes at 10\u00d7",1.58,2)
  txt(22,355,"Original micrographs with the measured outlines. Each crop is 55 \u00b5m wide.",1.04,1,muted)
  keys <- c("round","ellipsoidal","triangular","polyhedral")
  vars <- c("Belep", "Florido", "Florido", "Belep")
  f <- c("p2","p1","p1","p3")
  id <- c(48,39,8,54)
  for (i in seq_along(keys)) {
    a <- g[g$genotype==vars[i] & g$field==f[i] & g$object_id==id[i], ]
    stopifnot(nrow(a)==1, a$shape_call==keys[i], a$shape_status=="provisional")
    lab <- round(png::readPNG(file.path(root,"masks",paste0(a$image_id,".png"))) * 65535)
    img <- jpeg::readJPEG(file.path("data/example", images$file[match(a$image_id, images$image_id)]))
    x0 <- max(1,min(ncol(lab)-124,round(a$x_px)-62))
    y0 <- max(1,min(nrow(lab)-124,round(a$y_px)-62))
    xc <- x0 + 0:124
    yc <- y0 + 0:124
    mask <- lab[yc,xc] == id[i]
    left <- 22 + (i-1)*238
    right <- left+220
    rasterImage(as.raster(img[yc,xc,]),left,115,right,335,interpolate=TRUE)
    for (edge in contourLines(1:125,1:125,t(mask)*1,levels=0.5)) {
      x <- left+(edge$x-0.5)*220/125
      y <- 335-(edge$y-0.5)*220/125
      lines(x,y,col="#102739",lwd=4)
      lines(x,y,col="#B5FFED",lwd=1.8)
    }
    rect(left,108,right,115,border=NA,col=shape_colors[keys[i]])
    txt(left,83,tools::toTitleCase(keys[i]),1.25,2)
    txt(left,54,sprintf("%s  \u00b7  %s  \u00b7  #%d",vars[i],f[i],id[i]),.97,1,muted)
    txt(left,27,sprintf("%.0f \u00b5m\u00b2   /   axis ratio %.2f",a$area_um2,a$axis_ratio),.95,1,muted)
    rm(img,lab)
  }
}
compare <- function() {
  chart("Compare10x.png", 438)
  on.exit(dev.off())
  txt(22,409,"Comparing projected area at 10\u00d7",1.58,2)
  txt(22,375,"Godet  \u00b7  60 \u00b0C  \u00b7  All retained objects, including flagged contacts",1.03,1,muted)
  xx <- function(x) 215+606*x/2200
  for (v in seq(0,2000,500)) {
    segments(xx(v),70,xx(v),321,col=grey,lwd=1.2)
    txt(xx(v),49,v,.91,1,muted,.5)
  }
  txt(504,18,"Projected area (\u00b5m\u00b2)",.94,1,muted,.5)
  txt(22,338,"Variety",.95,2,muted)
  txt(126,338,"Field",.95,2,muted)
  txt(205,338,"10th to 90th percentiles    /    Thick bar = middle 50%",.95,2,muted)
  txt(940,338,"Median",.95,2,muted,1)
  for (i in seq_len(nrow(fields))) {
    d <- fields[i,]
    v <- g$area_um2[g$image_id==d$image_id]
    q <- quantile(v,c(.1,.25,.5,.75,.9))
    stopifnot(max(q) <= 2200)
    y <- 303-38*(i-1)-ifelse(i>=4,22,0)
    col <- if (i<4) teal else "#365B99"
    if (i==4) segments(20,y+30,950,y+30,col=grey)
    if(i %in% c(2,5)) txt(22,y,d$genotype,1.05,2,col)
    txt(126,y,d$field,.97,2)
    segments(xx(q[1]),y,xx(q[5]),y,col=col,lwd=2)
    segments(xx(q[2]),y,xx(q[4]),y,col=col,lwd=13,lend=2)
    points(xx(q[3]),y,pch=21,bg="white",col=ink,cex=1.3,lwd=2)
    txt(940,y,sprintf("%.1f",q[3]),1.04,2,col,1)
  }
}
atlas()
compare()
