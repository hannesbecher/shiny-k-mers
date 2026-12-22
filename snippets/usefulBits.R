install.packages("/Users/hbecher/git_repos/shiny-k-mers/Tetmer_2.3.2.tar.gz",
                 repo=NULL)


roxygen2::roxygenise(clean=TRUE)
library(Tetmer)
browseVignettes("Tetmer")



mySpec <- tetmer(E028)
mySpec <- tetmer(mySpec)
plot(mySpec, fitIndex = 1)
plot(mySpec, fitIndex = 2)

?plot.spectrum
plot(mySpec, residuals=TRUE)

plot(mySpec, residuals=TRUE, fitIndex = 2)

plot(mySpec, residuals="overlay", col=4, colFit=2, colResid=3)

plot(mySpec, residuals="overlay", fitIndex = 2)

plot(E028, residuals=TRUE)
plot(E028, residuals="overlay")

plot(1:10, type="l", col="orange", lwd=2)
?plot.spectrum
?expand.grid


getwd()
?write.spectrum
write.spectrum(mySpec, file="~/temp/mySpec.tsp")
write.spectrum(E030, file="~/temp/E030.tsp")
plot(E030, log="xy")



ee030 <- read.spectrum("~/temp/E030.tsp")
plot(ee030, log="xy")


msp <- read.spectrum("~/temp/mySpec.tsp")
plot(mySpec)
plot(msp)
msp@fits
mySpec@fits


# Non-interactive ---------------------------------------------------------

?fitSpectrum


?addFit
mySpec@fits
fit2 <- fitSpectrum(E028,
                    model  = "tal",
                    kcov   = c(35, 45),
                    vf     = c(1, 5),
                    log10theta  = c(-3, 0),
                    log10Mbp =  c(0, 3),
                    xrange = c(30, 200))
fit2@par
plot(fit2)
predict(fit2)
msp2 <- addFit(E028, fit2)
plot(msp2, residuals = "overlay")





# Peak width models -------------------------------------------------------

RO <- read.spectrum("~/git_repos/shiny-k-mers/data/G10000000P2T0.01C0.1333.hist21.withdel0.0.no0", nam = "test data")
plot(RO, xlim=c(1,150), ylim=c(0, 5e5))


# constant bias
constBiasMod <- expression(rbind(
  dnbinom(x=xrange,
          size=1/10^bias,
          mu=mm),
  dnbinom(x=xrange,
          size=1/10^bias,
          mu=mm*2)
))

# constant var factor
constVarMod <- expression(rbind(
  dnbinom(x=xrange,
          size = (mm * 1) / pmax(vf - 1, .Machine$double.eps),
          mu = mm * 1),
  dnbinom(x=xrange,
          size = (mm * 2) / pmax(vf - 1, .Machine$double.eps),
          mu = mm * 2)
))

plotEnv <- list(xrange=1:100,
                mm=30,
                bias=-2.1,
                vf=1.1)

plot(colSums(eval(constBiasMod,envir=plotEnv)))
plot(colSums(eval(constBiasMod,envir=plotEnv) * c(0.1,0.9)))

plot(colSums(eval(constVarMod,envir=plotEnv)))


factorDip <- expression(
  c(
    2*tth/(1+tth),
    1/(1+tth)
  )
)
ofunBias <- function(par, xrange, observed){
  mm = par[1]
  bias = par[2]
  gs = par[3]
  tth = par[4]
  sum((colSums(eval(constBiasMod, envir = list(xrange=xrange, mm=mm, bias=bias)) *
             eval(factorDip, envir = list(tth=tth)))*gs - observed)^2)
}


ofunVar <- function(par, xrange, observed){
  mm = par[1]
  vf = par[2]
  gs = par[3]
  tth = par[4]
  sum((colSums(eval(constVarMod, envir = list(xrange=xrange, mm=mm, vf=vf)) *
             eval(factorDip, envir = list(tth=tth)))*gs - observed)^2)
}


plot(RO, xlim=c(1,150), ylim=c(-5e4, 3e5))

fitXRange <- 10:120
ooBias <- optim(c(mm=30, bias=-2, gs=2e6, tth=0.1),
      ofunBias,
      xrange=fitXRange,
      observed=RO@data$count[fitXRange],
      upper = c(50, -1, 1e9, 10),
      lower=c(25, -10, 5e5, 0.1),
      method="L-BFGS-B")

ooVar <- optim(c(mm=30, vf=1.1, gs=2e6, tth=0.1),
      ofunVar,
      xrange=fitXRange,
      observed=RO@data$count[fitXRange],
      upper = c(50, 4, 1e9, tth=10),
      lower=c(25, 1.01, 5e5, tth=0.1),
      method="L-BFGS-B")

ooBias$par
ooVar$par

plot(RO, xlim=c(1,120), ylim=c(-5e4, 2e5), main="")
#grid()
yObs <- RO@data$count[fitXRange]
yBias <- colSums(eval(constBiasMod,envir=list(xrange=fitXRange, mm=ooBias$par[1], bias=ooBias$par[2])) *  
                eval(factorDip, envir=list(tth=ooBias$par[4]))) * ooBias$par[3]
yVf <- colSums(eval(constVarMod,envir=list(xrange=fitXRange, mm=ooVar$par[1], vf=ooVar$par[2])) *  
                eval(factorDip, envir=list(tth=ooVar$par[4]))) * ooVar$par[3]
points(x=fitXRange,
       y=yBias,
       type="l",
       col=2,
       lwd=3)
points(x=fitXRange,
       y=yVf,
       type="l",
       col=4,
       lwd=3)

sum((yObs-yBias)^2)
sum((yObs-yVf)^2)
sum(abs(yObs-yBias))
sum(abs(yObs-yVf))
points(fitXRange, (yObs-yBias)*5, col=2, pch=20)
points(fitXRange, (yObs-yVf)*5, col=4, pch=20)
abline(v=ooVar$par[1]*(1:2), lty=2, col="grey", lwd=2)
legend("topleft",
       fill=c(2,4),
       legend=c("Constant size param.", "Constant variance factor"))


# Demonstrate fitting -----------------------------------------------------

mySpec <- read.spectrum("~/git_repos/shiny-k-mers/data/testSpec.no0", nam = "test data")
plot(mySpec)
fit0 <- fitSpectrum(mySpec,
            model  = "d",
            kcov   = c(30, 60),
            vf     = c(1, 5),
            log10theta = c(-3, 0),
            log10Mbp   = c(-1, 1),
            xrange = c(15, 120))
mySpec <- addFit(mySpec, fit0)
plot(mySpec, residuals = "overlay")

plot(expectedSpectrum(fit0, xrange = c(15, 120), k=21), main="Expected spectrum")
