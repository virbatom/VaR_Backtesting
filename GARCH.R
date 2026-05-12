# Loading Libraries
options(scipen = 999)
library(car)
library(quantmod)
library(rugarch)
library(PerformanceAnalytics)
library(knitr)
library(tseries)
library(moments)

# 1. Helper Functions
# Download data (returns Prices and Returns)
get_data_pair <- function(ticker, start, end) {
  tryCatch({
    data <- getSymbols(ticker, src = "yahoo", from = start, to = end, auto.assign = FALSE)
    prices <- Cl(data) 
    returns <- diff(log(prices))
    return(list(Prices = prices, Returns = na.omit(returns)))
  }, error = function(e) { return(NULL) })
}

# Robust DQ Test (according to Blasques, Chap. 9 - Backtesting)
dq_test_robust <- function(realized, var_forecast, alpha = 0.05, lags = 4) {
  realized <- as.numeric(realized)
  var_forecast <- as.numeric(var_forecast)
  hits <- ifelse(realized < var_forecast, 1 - alpha, -alpha)
  n <- length(hits)
  if(n <= lags + 2) return(list(Statistic = NA, P_Value = NA))
  
  y <- hits[(lags + 1):n]
  X <- matrix(0, nrow = n - lags, ncol = lags + 2)
  X[, 1] <- 1 
  for (i in 1:lags) X[, i + 1] <- hits[(lags - i + 1):(n - i)]
  X[, lags + 2] <- var_forecast[(lags + 1):n]
  
  tryCatch({
    beta_hat <- solve(t(X) %*% X) %*% t(X) %*% y
    dq_stat <- (t(beta_hat) %*% t(X) %*% X %*% beta_hat) / (alpha * (1 - alpha))
    p_val <- 1 - pchisq(as.numeric(dq_stat), df = lags + 2)
    return(list(Statistic = as.numeric(dq_stat), P_Value = p_val))
  }, error = function(e) return(list(Statistic = NA, P_Value = NA)))
}

# 2. Data Preparation and Exploratory Analysis
tickers <- c("AAPL", "JPM", "AMD", "XOM")
start_date <- "2010-01-04"
end_date   <- "2023-01-01"
split_date <- "2020-02-10" # Split date

data_store <- list()
price_store <- list()
eda_results <- data.frame(Ticker=character(), ADF_p=numeric(), ARCH_LM_p=numeric(), Kurtosis=numeric())

for (ticker in tickers) {
  raw <- get_data_pair(ticker, start_date, end_date)
  if(!is.null(raw)) {
    data_store[[ticker]] <- raw$Returns
    price_store[[ticker]] <- raw$Prices
    
    # Tests (ADF, ARCH, Kurtosis)
    ret <- raw$Returns
    adf <- adf.test(ret)
    arch <- Box.test(ret^2, lag=12, type="Ljung-Box")
    kurt <- kurtosis(ret)
    
    eda_results <- rbind(eda_results, data.frame(Ticker=ticker, ADF_p=adf$p.value, ARCH_LM_p=arch$p.value, Kurtosis=kurt))
  }
}

print("Statistical Properties of Returns:")
print(eda_results)

# 3. ARCH Effect Visualization
par(mfrow=c(2,4))
for (ticker in tickers) {
  ret <- data_store[[ticker]] 
  if (!is.null(ret)) acf(ret, main = paste("ACF returns:", ticker))
}
for (ticker in tickers) {
  ret <- data_store[[ticker]]
  if (!is.null(ret)) acf(ret^2, main = paste("ACF squared:", ticker))
}

# 4. Model Estimation and Prediction
results_store <- list()
fits_store <- list()
final_metrics <- data.frame()

for (ticker in names(data_store)) {
  returns <- data_store[[ticker]]
  n_start <- length(returns[paste0("/", split_date)])
  if(n_start >= length(returns)) next
  
  # Model specifications
  spec_garch <- ugarchspec(variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
                           mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                           distribution.model = "std")
  spec_egarch <- ugarchspec(variance.model = list(model = "eGARCH", garchOrder = c(1, 1)),
                            mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
                            distribution.model = "std")
  
  # Rolling estimation
  roll_garch <- ugarchroll(spec_garch, data = returns, n.start = n_start, refit.every = 10, 
                           refit.window = "moving", solver = "hybrid")
  roll_egarch <- ugarchroll(spec_egarch, data = returns, n.start = n_start, refit.every = 10, 
                            refit.window = "moving", solver = "hybrid")
  
  # Fit full model
  fits_store[[ticker]] <- list(garch = ugarchfit(spec_garch, data = returns),
                               egarch = ugarchfit(spec_egarch, data = returns))
  
  # Backtesting loop
  for(mod in c("garch", "egarch")) {
    r_obj <- if(mod=="garch") roll_garch else roll_egarch
    df <- as.data.frame(r_obj)
    
    realized <- df$Realized
    mu <- df$Mu
    sig <- df$Sigma
    shp <- if("Shape" %in% names(df)) df$Shape else rep(mean(df$Shape, na.rm=TRUE), nrow(df))
    
    alpha <- 0.05
    q <- qdist("std", p = alpha, shape = shp)
    var_f <- mu + sig * q
    
    pdf_q <- ddist("std", y = q, shape = shp)
    es_std_term <- ((shp + q^2) / (shp - 1)) * (pdf_q / alpha)
    es_f <- mu - sig * es_std_term
    
    if(is.null(results_store[[ticker]])) results_store[[ticker]] <- list()
    results_store[[ticker]][[mod]] <- list(Realized=realized, VaR=var_f, ES=es_f, 
                                           Dates=as.Date(rownames(df)), Sigma=sig)
    
    dq <- dq_test_robust(realized, var_f)
    fit_obj <- if(mod=="garch") fits_store[[ticker]]$garch else fits_store[[ticker]]$egarch
    aic_val <- infocriteria(fit_obj)[1] 
    
    vol_proxy <- abs(realized)
    mse_val <- mean((sig - vol_proxy)^2, na.rm = TRUE)
    
    final_metrics <- rbind(final_metrics, data.frame(
      Ticker = ticker, Model = mod, AIC = round(aic_val, 4), DQ_Pval = round(dq$P_Value, 4), 
      Avg_VaR = mean(var_f), Avg_ES = mean(es_f), VaR_Breaches = sum(realized < var_f),
      ES_Breaches = sum(realized < es_f), MSE = round(mse_val, 6)
    ))
  }
}

# 5. Visualizations
# Price and Returns
par(mfrow = c(4, 2), mar = c(2, 4, 2, 1)) 
for(ticker in tickers) {
  if(!is.null(price_store[[ticker]])) {
    plot(as.zoo(price_store[[ticker]]), main = paste(ticker, "- Price"), col = "blue")
    abline(v = as.Date(split_date), col = "red", lwd = 2)
    plot(as.zoo(data_store[[ticker]]), main = paste(ticker, "- Returns"), col = "blue")
    abline(v = as.Date(split_date), col = "red", lwd = 2)
  }
}

# Volatility Comparison
par(mfrow = c(2, 2))
for(ticker in tickers) {
  r_g <- results_store[[ticker]]$garch
  r_e <- results_store[[ticker]]$egarch
  plot(r_g$Dates, r_g$Sigma, type="l", main=paste(ticker, "Volatility"), col="black", ylab="Sigma")
  lines(r_e$Dates, r_e$Sigma, col="orange")
  legend("topleft", legend=c("GARCH", "EGARCH"), col=c("black", "orange"), lty=1, cex=0.8)
}

# VaR and ES Prediction
par(mfrow = c(2, 2))
for(ticker in tickers) {
  res_g <- results_store[[ticker]]$garch
  res_e <- results_store[[ticker]]$egarch
  plot(as.zoo(res_g$Realized), main = paste(ticker, "- Risk"), col = "grey", ylab = "Value")
  lines(as.zoo(res_g$VaR), col = "red")        
  lines(as.zoo(res_g$ES), col = "blue", lty = 2) 
  lines(as.zoo(res_e$VaR), col = "orange")           
  lines(as.zoo(res_e$ES), col = "darkgreen", lty = 2) 
}

# News Impact Curves
par(mfrow = c(2, 2))
for(ticker in names(fits_store)) {
  ni <- newsimpact(fits_store[[ticker]]$egarch)
  plot(ni$zx, ni$zy, type="l", col="red", lwd=2, main=paste(ticker, "NIC (EGARCH)"), xlab="Shock", ylab="Vol")
}

# Sign Bias Test
sign_bias_results <- data.frame()
for(ticker in tickers) {
  sb <- signbias(fits_store[[ticker]]$garch)
  pval <- sb$prob[rownames(sb) == "Joint Effect"]
  sign_bias_results <- rbind(sign_bias_results, data.frame(Ticker = ticker, P_Val = round(pval, 4), 
                                                           Conclusion = ifelse(pval < 0.05, "Use EGARCH", "GARCH OK")))
}

# 6. Conclusion Output
print("--- Final Model Validation Results ---")
print(final_metrics)
print("--- Engle & Ng Sign Bias Test ---")
print(sign_bias_results)