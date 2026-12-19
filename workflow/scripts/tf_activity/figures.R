# Figures of the nested prediction: held-out RMSE by time label, and paired changes
# candidate - baseline with participant-bootstrap 95% intervals.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "tf_activity.R"))
rule <- load_rule()
d <- read_csv_typed(rule$input$timewise_rmse, "model")
models <- unique(d$model)
palette <- c(M0="#343434",VIPER_batch_adjusted="#007c91",VIPER_original="#bd6a2a")
png(rule$output$fig_timewise,width=1400,height=900,res=150)
par(mar=c(5,5,4,2))
plot(range(d$minute),range(d$rmse),type="n",xlab="Recorded-clock label (minutes)",ylab="Person-balanced held-out RMSE (source glucose units)",
    main="Fixed-effect prediction for held-out participants")
for(m in models) {
    z <- d[d$model==m,];lines(z$minute,z$rmse,col=palette[m],lwd=2,type="b",pch=16)
}
legend("topright",legend=models,col=palette[models],lwd=2,bty="n")
invisible(dev.off())
c <- read_csv_typed(rule$input$comparisons, c("candidate","outcome"))
outcomes <- unique(c$outcome)
titles <- c("Glucose curve","Incremental AUC 0-120","Late excursion 120-180")
png(rule$output$fig_paired,width=1800,height=1100,res=150)
par(mfrow=c(2,3),mar=c(5,5,3,1),oma=c(1,0,2,0))
for(metric in c("delta_rmse","delta_r2")) for(j in seq_along(outcomes)) {
    z <- c[c$outcome==outcomes[j],]
    lo <- z[[paste0(metric,"_ci_low")]];hi <- z[[paste0(metric,"_ci_high")]]
    plot(seq_len(nrow(z)),z[[metric]],ylim=range(lo,hi,0),xlim=c(.5,nrow(z)+.5),xaxt="n",pch=16,
        xlab="",ylab=if(metric=="delta_rmse") "RMSE change: candidate - M0" else "Predictive R2 change: candidate - M0",
        main=titles[j],col=palette[z$candidate])
    axis(1,at=seq_len(nrow(z)),labels=ifelse(z$candidate=="VIPER_batch_adjusted","Adjusted VIPER","Original VIPER"))
    segments(seq_len(nrow(z)),lo,seq_len(nrow(z)),hi,col=palette[z$candidate],lwd=2)
    abline(h=0,lty=2,col="grey50")
}
mtext("Paired 95% participant-bootstrap intervals | fixed folds and frozen RNA representation",outer=TRUE,line=.5)
invisible(dev.off())
cat("figures written: held-out RMSE by time label; paired changes for", nrow(c), "candidate-outcome pairs\n")
