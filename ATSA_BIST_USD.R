# Kutay Atak
# Data: BIST_USD.txt, two series from the central bank of Turkiye:
# (CBRT EVDS, evds3.tcmb.gov.tr) from January 2005 to November 2026:
#   BIST = BIST100 stock price index in lira 
#   USD  = lira per US dollar
###############################################################################
rm(list = ls())
library(CADFtest); library(forecast); library(vars); library(urca); library(fGarch)
set.seed(1)   # the bootstrap bands are random


## 1. DATA 
mydata <- read.table(file = "BIST_USD.txt", header = TRUE)
BIST_ts <- ts(mydata$BIST, frequency = 12, start = c(2005, 1))
USD_ts  <- ts(mydata$USD,  frequency = 12, start = c(2005, 1))
n <- length(BIST_ts) # 263 months


## 2. FIRST LOOK 
logBIST_ts <- log(BIST_ts); logUSD_ts <- log(USD_ts)
ts.plot(logBIST_ts - logBIST_ts[1], logUSD_ts - logUSD_ts[1], col = c("purple", "orange"),
lwd = 4, main = "BIST 100 (purple) and USD/TRY (orange) log change")
BIST_ts[n] / BIST_ts[1]; USD_ts[n] / USD_ts[1]     # 40 and 38 times higher
BISTUSD_ts <- BIST_ts / USD_ts             # the BIST in dollars
ts.plot(BISTUSD_ts, main = "BIST 100 in dollars")
BISTUSD_ts[1]; BISTUSD_ts[n]     # almost no gain in dollars


## 3. UNIVARIATE:  BIST
## 3.1 Trend type
max.lag <- round(sqrt(n))   # 16
CADFtest(logBIST_ts, type = "trend", criterion = "BIC", max.lag.y = max.lag)   # p = 0.88, unit root
CADFtest(logUSD_ts, type = "trend", criterion = "BIC", max.lag.y = max.lag)    # p = 0.59, unit root
dlogBIST_ts <- diff(logBIST_ts); dlogUSD_ts <- diff(logUSD_ts)    # go in differences
CADFtest(dlogBIST_ts, type = "drift", criterion = "BIC", max.lag.y = max.lag)  # p < 0.001, stationary
CADFtest(dlogUSD_ts, type = "drift", criterion = "BIC", max.lag.y = max.lag)   # p < 0.001, so both are I(1)

## 3.2 month effect
monthplot(dlogBIST_ts)
month <- rep(c(2:12, 1), 22)[1:(n - 1)]  
D <- diag(12)[month, 1:11]    
anova(lm(dlogBIST_ts ~ D), lm(dlogBIST_ts ~ 1))  # p=0.27, therefore no month effect

## 3.3 Specification: correlograms and a SARIMA grid search
Box.test(dlogBIST_ts, lag = max.lag, type = "Ljung-Box") 
#p = 0.16 close to white noise
par(mfrow = c(1, 2)); acf(dlogBIST_ts); pacf(dlogBIST_ts); par(mfrow = c(1, 1))
# the last lag outside the bounds is 7 months in the ACF and 14 in the PACF, so MA(7) and AR(14)
# SARIMA in case of seasonality: every order with p + q + P + Q <= 5, best by SIC.
# 5 is chosen by easier computation but it was enough here.
pp <- c(); qq <- c(); PP <- c(); QQ <- c(); SIC <- c()
for (P in 0:1) for (Q in 0:1) for (p in 0:(5 - P - Q)) for (q in 0:(5 - P - Q - p)) {
  fit <- arima(dlogBIST_ts, order = c(p, 0, q), seasonal = list(order = c(P, 0, Q)))
  pp <- c(pp, p); qq <- c(qq, q); PP <- c(PP, P); QQ <- c(QQ, Q); SIC <- c(SIC, AIC(fit, k = log(n - 1)))
}
round(cbind(p = pp, q = qq, P = PP, Q = QQ, SIC), 1) # 61 combinations
# the lowest SIC is (0,0,0)(0,0,0) random walk with drift 

## 3.4 Estimation and validation of four models
fit_rw   <- arima(dlogBIST_ts, order = c(0, 0, 0))  # M1: random walk with drift
fit_ar14 <- arima(dlogBIST_ts, order = c(14, 0, 0))
fit_ma7  <- arima(dlogBIST_ts, order = c(0, 0, 7))
fit_sar  <- arima(dlogBIST_ts, order = c(0, 0, 0), seasonal = list(order = c(1, 0, 0)))
models <- list(M1 = fit_rw, AR14 = fit_ar14, MA7 = fit_ma7, SARIMA = fit_sar)
par(mfrow = c(2, 2)); for (m in names(models)) acf(models[[m]]$residuals, main = m); par(mfrow = c(1, 1))
LB_p <- c(); AIC_m <- c(); SIC_m <- c()
for (m in names(models)) {
  LB_p[m]  <- Box.test(models[[m]]$residuals, lag = max.lag, type = "Ljung-Box")$p.value
  AIC_m[m] <- AIC(models[[m]]); SIC_m[m] <- AIC(models[[m]], k = log(n - 1))
}

round(cbind(LB_p, AIC = AIC_m, SIC = SIC_m), 2)      # all white noise. M1 has the lowest AIC and SIC
abs(fit_ar14$coef / sqrt(diag(fit_ar14$var.coef)))  # 4 of the 14 AR terms have |t| > 1.96
abs(fit_ma7$coef / sqrt(diag(fit_ma7$var.coef)))     # none of the 7 MA terms
abs(fit_sar$coef / sqrt(diag(fit_sar$var.coef)))     # seasonal AR: t = 1.3, not significant
# all four are valid. we keep the simplest one which is M1
drift <- fit_rw$coef[1]; sigma <- sqrt(fit_rw$sigma2)
drift; sigma   # 1.41% increase and 8.1% volatility a month

## 3.5 Volatility 
res <- fit_rw$residuals
mean((res - mean(res))^4) / mean((res - mean(res))^2)^2      # kurtosis 3.8 is above 3 means fat tails
acf(res^2)
Box.test(res^2, lag = max.lag, type = "Ljung-Box") # p < 0.001, so volatility comes in waves
fit_garch <- garchFit(~garch(1, 1), data = dlogBIST_ts)
summary(fit_garch)
# alpha1 + beta1 = 0.090 + 0.831 = 0.92 is below 1, so the variance is stationary
# standardized residuals: Jarque-Bera p = 0.14 and Shapiro-Wilk p = 0.42, so normal ML is fine
# Ljung-Box on R: p = 0.06 to 0.16, white noise. On R^2 and LM Arch: p = 0.02 to 0.06,
# so a little ARCH is left at lag 10, but much less than before (p < 0.001)
plot(fit_garch, which = 3)                                   # the returns with 2 conditional SDs


## 4. FORECAST AND MODEL COMPARISON 
## 4.1 Forecast 12 months with M1: Yt + h * a
expected <- ts(logBIST_ts[n] + (1:12) * drift, frequency = 12, start = c(2026, 12))
lower <- expected - qnorm(0.975) * sigma * sqrt(1:12)
upper <- expected + qnorm(0.975) * sigma * sqrt(1:12)
exp(cbind(lower, expected, upper))                           # November 2027: 12965 [7493; 22433]
sd_g <- predict(fit_garch, n.ahead = 12)$standardDeviation
exp(logBIST_ts[n] + 12 * drift + c(-1, 1) * qnorm(0.975) * sqrt(12 * mean(sd_g^2)))   # GARCH interval for Nov 2027: [7194; 23363]
plot.ts(logBIST_ts, xlim = c(2019, 2028), ylim = c(6.7, 10.1))
lines(expected, col = "red"); lines(lower, col = "blue"); lines(upper, col = "blue")

## 4.2 Expanding window
y <- logBIST_ts 
S <- round(0.75 * n)     # the first window ends in May 2021
MAE <- c(); DM_p <- c()
for (h in c(1, 12)) {
  e_M1 <- c(); e_AR14 <- c(); e_MA7 <- c(); e_SAR <- c(); e_M3 <- c()
  for (i in S:(n - h)) {
    r <- ts(diff(y[1:i]), frequency = 12)    # returns up to month i
    # forecast of the log index = last value + the h forecast returns, which add up to h * their mean
    e_M1   <- c(e_M1,   y[i + h] - y[i] - h * mean(r))     # M1: the drift is the mean return
    e_AR14 <- c(e_AR14, y[i + h] - y[i] - h * mean(predict(arima(r, order = c(14, 0, 0)), n.ahead = h)$pred))
    e_MA7  <- c(e_MA7,  y[i + h] - y[i] - h * mean(predict(arima(r, order = c(0, 0, 7)), n.ahead = h)$pred))
    e_SAR  <- c(e_SAR,  y[i + h] - y[i] - h * mean(predict(arima(r, order = c(0, 0, 0),
                          seasonal = list(order = c(1, 0, 0))), n.ahead = h)$pred))
    e_M3   <- c(e_M3,   y[i + h] - y[i])  # M3: random walk without drift
  }
  MAE  <- cbind(MAE, MAE = 100 * c(M1 = mean(abs(e_M1)), AR14 = mean(abs(e_AR14)), MA7 = mean(abs(e_MA7)),
                                   SARIMA = mean(abs(e_SAR)), M3 = mean(abs(e_M3))))
  DM_p <- cbind(DM_p, DM_p = c(M1 = NA, AR14 = dm.test(e_M1, e_AR14, h = h, power = 1)$p.value,
                               MA7 = dm.test(e_M1, e_MA7, h = h, power = 1)$p.value,
                               SARIMA = dm.test(e_M1, e_SAR, h = h, power = 1)$p.value,
                               M3 = dm.test(e_M1, e_M3, h = h, power = 1)$p.value))
}
cbind(round(MAE, 1), round(DM_p, 2))    # 1 month and then 12 months. MAE is in % of the index
# only M3 differs from M1 (12 months, p < 0.001), so we keep the drift


## 5. MULTIVARIATE: BIST AND DOLLAR
## 5.1 Short run effect with the returns
dlogdata <- data.frame(diff(log(mydata$BIST)), diff(log(mydata$USD)))
names(dlogdata) <- c("dlogBIST", "dlogUSD")
ccf(dlogdata$dlogBIST, dlogdata$dlogUSD, lag.max = 12)   # one clear bar in the same month (-0.26)
fit_dlm <- lm(dlogBIST_ts ~ dlogUSD_ts)
summary(fit_dlm)      # -0.46 (t = -4.4): short term negative correlation significant

Box.test(fit_dlm$residuals, lag = max.lag, type = "Ljung-Box")   # p = 0.10, valid
VARselect(dlogdata, lag.max = 10, type = "const")            # SC picks 1 lag
BIST0 <- dlogBIST_ts[-1]; BIST1 <- dlogBIST_ts[-(n - 1)]     # this month and last month
USD0  <- dlogUSD_ts[-1];  USD1  <- dlogUSD_ts[-(n - 1)]
fit_adlm <- lm(BIST0 ~ BIST1 + USD1)
Box.test(fit_adlm$residuals, lag = max.lag, type = "Ljung-Box")  # valid
anova(fit_adlm, lm(BIST0 ~ BIST1))                           # Granger, dollar to BIST: p = 0.09
anova(lm(USD0 ~ USD1 + BIST1), lm(USD0 ~ USD1))              # BIST to dollar: p = 0.20
# these models use returns so they miss the long run

## 5.2 Long run: co-integration
fit_ci <- lm(logBIST_ts ~ logUSD_ts)
CADFtest(fit_ci$residuals, type = "drift", criterion = "BIC", max.lag.y = max.lag)
# Engle-Granger: -2.67 is above the critical value -3.41, so no cointegration found
logdata <- data.frame(log(mydata$BIST), log(mydata$USD))
names(logdata) <- c("logBIST", "logUSD")
VARselect(logdata, lag.max = 10, type = "const") # SC picks 1 lag, but ca.jo needs K >= 2
# ecdet = "none" puts the constant in the VAR since both series drift up
trace_test <- ca.jo(logdata, type = "trace", K = 2, ecdet = "none", spec = "transitory")
summary(trace_test)       # r = 0: 22.66 > 17.95, r <= 1: 3.64 < 8.18
maxeigen_test <- ca.jo(logdata, type = "eigen", K = 2, ecdet = "none", spec = "transitory")
summary(maxeigen_test)   # 19.02 > 14.90 and 3.64 < 8.18. one relation


fit_vecm <- cajorls(trace_test, r = 1)
fit_vecm   # beta = (1, -1.08): BIST +1.08% when the dollar rises 1%
summary(fit_vecm$rlm)   # ect1: BIST -0.053 (t = -3.7), dollar -0.010 (t = -1.2)
# so the BIST closes 5% of the gap each month and the dollar does not react
ect <- logdata$logBIST + fit_vecm$beta[2, 1] * logdata$logUSD
gap <- ts(100 * (exp(ect - mean(ect)) - 1), frequency = 12, start = c(2005, 1))
ts.plot(gap, main = "BIST 100 above or below its long-run dollar level, in %")
gap[n]    # -33: the BIST is a third below its long-run level


## 5.3 Validation, irf and forecast of the VECM
fit_var_vecm <- vec2var(trace_test, r = 1)
Box.test(resid(fit_var_vecm)[, 1], lag = max.lag, type = "Ljung-Box")   # BIST: p = 0.11
Box.test(resid(fit_var_vecm)[, 2], lag = max.lag, type = "Ljung-Box")   # dollar: p = 0.64, white noise
irf_vecm <- irf(fit_var_vecm, ortho = FALSE, boot = TRUE, n.ahead = 36)
plot(irf_vecm)

round(10 * cbind(irf_vecm$irf$logUSD[, 1], irf_vecm$Lower$logUSD[, 1], irf_vecm$Upper$logUSD[, 1])[c(4, 13, 37), ], 1)
# 6.6% after 12 months and 11.5% after 36. The band is above 0 from month 3
# (this can move by a month, because the bootstrap is random)
10 * irf(fit_var_vecm, ortho = FALSE, boot = FALSE, n.ahead = 240)$irf$logUSD[241, ]   # long run: BIST 13.7%, dollar 12.7%
exp(predict(fit_var_vecm, n.ahead = 12)$fcst$logBIST[12, 1:3])   # November 2027: 16050 [10670; 24143]


MAE_V <- c(); DM_V <- c()
for (h in c(1, 12)) {
  e_M1 <- c(); e_VECM <- c()
  for (i in S:(n - h)) {
    e_M1   <- c(e_M1, y[i + h] - y[i] - h * mean(diff(y[1:i])))
    fit_i  <- vec2var(ca.jo(logdata[1:i, ], type = "trace", K = 2, ecdet = "none", spec = "transitory"), r = 1)
    e_VECM <- c(e_VECM, y[i + h] - predict(fit_i, n.ahead = h)$fcst$logBIST[h, 1])
  }
  MAE_V <- cbind(MAE_V, MAE = 100 * c(M1 = mean(abs(e_M1)), VECM = mean(abs(e_VECM))))
  DM_V  <- c(DM_V, dm.test(e_M1, e_VECM, h = h, power = 1)$p.value)
}
round(MAE_V, 1); round(DM_V, 2) 
# VECM 6.9 and 36.1, DM p = 0.52 and 0.99. no real gain from dollar 





# APPENDIX: ONLY FOR PLOTS FOR THE PRESENTATION
B<-"#257de0";O<-"#f47230";L<-"#cce3fd";G<-"#666666";K<-"#3a3a3a";op<-par(c("mfrow","mar","mgp","las","tcl","xaxs","fg","col.axis"))
f<-function(x,y,t,c="",xl="",lg="",r=1){par(mar=c(2+1.3*(xl!="")+1.2*(c!=""),4,2.6,r),mgp=c(2.4,.6,0),las=1,tcl=-.35,xaxs="i",fg=K,col.axis=G)
plot(NA,xlim=x,ylim=y,log=lg,axes=F,xlab="",ylab="");l<-grconvertX(.01,"nfc")
mtext(t,3,1,adj=0,at=l,font=2,cex=1.2);mtext(xl,1,2.2,col=G);mtext(c,1,if(xl=="")2 else 3.4,adj=0,at=l,cex=.86,col=G)}
gy<-function(a,b=a){abline(h=a,col="#e3e6ea",lwd=1.4);axis(2,a,b,lwd=0)}
ax<-function(a){axis(1,a,lwd=0,lwd.ticks=1.4);axis(1,par("usr")[1:2],F,lwd=1.7,lwd.ticks=0)}
bg<-function(x)format(round(x),big.mark=",",trim=T)
pc<-function(x)paste0(x,"%")
bd<-qnorm(.975)/sqrt(n-1)
br<-function(x,r,a,y,t,c,xl){f(range(x)+c(-.9,.9),y,t,c,xl);gy(seq(-.3,.3,.1),sprintf("%.1f",seq(-.3,.3,.1)));ax(a);abline(h=c(-bd,bd),lty=2,col=B,lwd=2);rect(x-.31,0,x+.31,r,col=ifelse(abs(r)>bd,O,B),border=NA);abline(h=0,col=K,lwd=1.4)}
tt<-as.numeric(time(BIST_ts));yr<-seq(2005,2026,3)
iB<-100*BIST_ts/BIST_ts[1];iU<-100*USD_ts/USD_ts[1];a<-c(100,200,500,1000,2000,5000)
f(c(2004.8,2027.2),range(iB,iU),"Index, January 2005 = 100 (log scale)","Source: CBRT EVDS, month-end values",lg="y",r=7)
gy(a,bg(a));ax(yr);lines(tt,iB,col=B,lwd=3.7);lines(tt,iU,col=O,lwd=3.7);points(rep(tt[n],2),c(iB[n],iU[n]),pch=16,col=c(B,O),cex=1.3)
text(tt[n]+.3,c(iB[n]*1.18,iU[n]/1.18),sprintf(c("BIST 100  ×%.0f","USD/TRY  ×%.0f"),c(iB[n],iU[n])/100),adj=0,font=2,col=c(B,O),cex=1.14,xpd=NA);par(op)
a<-c(1,6,12,18,24);par(mfrow=c(1,2))
br(1:24,acf(dlogBIST_ts,24,plot=F)$acf[2:25],a,c(-.3,.3),"Correlogram (ACF)",sprintf("Ljung-Box test, 16 lags: p = %.2f",Box.test(dlogBIST_ts,lag=max.lag,type="Ljung-Box")$p.value),"Lag (months)")
br(1:24,pacf(dlogBIST_ts,24,plot=F)$acf[1:24],a,c(-.3,.3),"Partial correlogram (PACF)",sprintf("Dashed lines: 95%% bounds ±%.2f",bd),"Lag (months)");par(op)
cf<-fit_garch@fit$coef;s<-fit_garch@sigma.t;tr<-tt[-1];rr<-100*as.numeric(dlogBIST_ts);lo<-100*(cf["mu"]-1.96*s);hi<-100*(cf["mu"]+1.96*s);ou<-rr<lo|rr>hi
f(c(2004.9,2027.1),c(-40,40),"Monthly BIST 100 return and its GARCH(1,1) 95% band",sprintf("Orange: the %d months outside the band",sum(ou)))
gy(seq(-40,40,20),pc(seq(-40,40,20)));ax(yr);polygon(c(tr,rev(tr)),c(lo,rev(hi)),col=L,border=NA);abline(h=0,col=K,lwd=1.1);lines(tr,rr,col="#a3acb9",lwd=1.6);points(tr[ou],rr[ou],pch=16,col=O,cex=1.1);par(op)
p<-169:n;tf<-tt[n]+(0:12)/12;v<-c(BIST_ts[n],exp(expected));lo<-c(BIST_ts[n],exp(lower));hi<-c(BIST_ts[n],exp(upper));a<-c(1000,2000,5000,10000,20000)
f(c(2018.9,2028.1),range(BIST_ts[p],hi),"BIST 100 and the 12-month forecast (log scale)","Model: random walk with drift. Dashed line: forecast. Band: 95% prediction interval.",lg="y",r=4)
gy(a,bg(a));ax(2019:2028);polygon(c(tf,rev(tf)),c(lo,rev(hi)),col=L,border=NA)
lines(tt[p],BIST_ts[p],col=B,lwd=3.7);lines(tf,v,col=B,lwd=3.7,lty="22");points(tf[c(1,13)],v[c(1,13)],pch=16,col=B,cex=1.3)
text(tf[13]+.12,c(v[13],hi[13],lo[13]),bg(c(v[13],hi[13],lo[13])),adj=0,font=c(2,1,1),col=c("black",G,G),cex=c(1.14,.98,.98),xpd=NA)
text(tf[1],v[1]/1.4,paste("Nov 2026:",bg(v[1])),adj=1,cex=.98);par(op)
cc<-ccf(dlogdata$dlogBIST,dlogdata$dlogUSD,12,plot=F)$acf[,1,1]
br(-12:12,cc,seq(-12,12,3),c(-.32,.2),"Correlation of BIST returns with USD/TRY changes",sprintf("Dashed lines: 95%% bounds ±%.2f",bd),"Lag in months (negative: stocks move first, positive: dollar moves first)")
text(.6,cc[13],sprintf("same month: %.2f",cc[13]),adj=0,font=2,cex=1.14);par(op)
g<-as.numeric(gap);a<-c(-50,0,50,100);f(c(2004.8,2027.2),c(-62,105),"Distance of the BIST from its long-run dollar level (VECM)",r=8)
gy(a,pc(a));ax(yr);polygon(c(tt,rev(tt)),c(pmax(g,0),rep(0,n)),col=L,border=NA);polygon(c(tt,rev(tt)),c(pmin(g,0),rep(0,n)),col="#fde3d3",border=NA)
abline(h=0,col=K,lwd=1.1);lines(tt,g,col=B,lwd=2.8);points(tt[n],g[n],pch=16,col=B,cex=1.3)
text(tt[n],g[n],sprintf("  Nov 2026: %.0f%%",g[n]),adj=0,font=2,cex=1.1,xpd=NA)
text(tt[n],100,"BIST above its long-run level",adj=1,col=B,font=2,cex=1.06);text(tt[3],-58,"BIST below its long-run level",adj=0,col=O,font=2,cex=1.06);par(op)
v2<-vec2var(ca.jo(logdata[,2:1],type="trace",K=2,ecdet="none",spec="transitory"),r=1);i2<-irf(v2,impulse="logUSD",boot=T,n.ahead=36);k<-10/i2$irf$logUSD[1,1]
I<-k*cbind(i2$irf$logUSD[,2],i2$Lower$logUSD[,2],i2$Upper$logUSD[,2]);l2<-irf(v2,impulse="logUSD",boot=F,n.ahead=240)$irf$logUSD;lr<-10*l2[241,2]/l2[1,1];m<-0:36;a<-seq(-10,15,5)
f(c(-.4,37),c(-10,lr+1),"Response of the BIST 100 to a 10% rise of the dollar","VECM impulse response, dollar shock first, 95% bootstrap band (100 runs)","Months after the shock",r=4)
gy(a,pc(a));ax(seq(0,36,6));polygon(c(m,rev(m)),c(I[,2],rev(I[,3])),col=L,border=NA)
abline(h=0,col=K,lwd=1.1);abline(h=lr,lty=2,col=G,lwd=1.4);lines(m,I[,1],col=B,lwd=4.5);points(c(0,12,36),I[c(1,13,37),1],pch=16,col=c(O,B,B),cex=1.4)
text(.8,I[1,1],sprintf("%.1f%% in the same month",I[1,1]),adj=0,font=2,cex=1.1,col=O);text(12.6,I[13,1]-1.6,sprintf("+%.1f%% after 1 year",I[13,1]),adj=0,font=2,cex=1.1)
text(36.8,I[37,1],sprintf("+%.1f%%",I[37,1]),adj=0,font=2,cex=1.1,xpd=NA);text(0,lr+.8,sprintf("long run +%.1f%%",lr),adj=0,col=G,cex=.98);par(op)
round(I[c(1,2,13,37),],1);lr
