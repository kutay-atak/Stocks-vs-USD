# Extra checks, not part of the course assignment.
# Does the long-run relation depend on the number of lags or on the period?
# And when is the BIST response to a dollar shock significant?
library(urca); library(vars)
mydata <- read.table("BIST_USD.txt", header = TRUE)
logdata <- data.frame(logBIST = log(mydata$BIST), logUSD = log(mydata$USD))
stopifnot(nrow(logdata) == 263, mydata$DATE[c(1, 263)] == c("2005-01", "2026-11"))

johansen <- function(from, to, K) {
  x <- logdata[mydata$DATE >= from & mydata$DATE <= to, ]
  j <- ca.jo(x, type = "trace", K = K, ecdet = "none", spec = "transitory")
  data.frame(from, to, months = nrow(x), K, trace = round(j@teststat[2], 2), critical_5pct = j@cval[2, 2],
             long_run = round(-cajorls(j, r = 1)$beta[2, 1], 2))
}

## 1. Number of lags, full sample
do.call(rbind, lapply(2:6, function(K) johansen("2005-01", "2026-11", K)))
# the trace test finds the relation with every K

## 2. Period, K = 2
rbind(johansen("2005-01", "2017-12", 2), johansen("2005-01", "2020-12", 2),
      johansen("2010-01", "2026-11", 2), johansen("2015-01", "2026-11", 2))
# no relation at 5% in any shorter period. Shorter samples also make the test weaker

## 3. Response to a 10% dollar rise, dollar first, 1000 bootstrap runs
set.seed(1)
v <- vec2var(ca.jo(logdata[, 2:1], type = "trace", K = 2, ecdet = "none", spec = "transitory"), r = 1)
i <- irf(v, impulse = "logUSD", response = "logBIST", boot = TRUE, runs = 1000, n.ahead = 36)
k <- 10 / irf(v, impulse = "logUSD", boot = FALSE, n.ahead = 1)$irf$logUSD[1, 1]
band <- k * cbind(response = i$irf$logUSD[, 1], lower = i$Lower$logUSD[, 1], upper = i$Upper$logUSD[, 1])
rownames(band) <- 0:36
round(band[c(1, 2, 7, 11, 12, 13, 37), ], 1)
which(band[, "lower"] > 0)[1] - 1   # first month with a significant rise

png("figures/irf.png", width = 1650, height = 924, res = 150)
par(mar = c(4, 4, 3, 1), las = 1)
matplot(0:36, band, type = "n", xlab = "Months after the shock", ylab = "%",
        main = "Response of the BIST 100 to a 10% rise of the dollar")
polygon(c(0:36, 36:0), c(band[, "lower"], rev(band[, "upper"])), col = "#cce3fd", border = NA)
abline(h = 0, col = "#3a3a3a"); lines(0:36, band[, "response"], col = "#257de0", lwd = 4)
dev.off()
