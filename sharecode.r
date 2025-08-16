# manually code all the scenarios in the diagram
scenarios <- function(s,evidence_source,ids) {
	if(s=="a") {
		indices <- evidence_source=="true_negative"
	}
	if(s %in% c("b","c")) {
		indices <- evidence_source=="claims-"
	}
	if(s %in% c("d","e")) {
		indices <- evidence_source %in% c("claims+long","positive claim, negative nlp")
	}
	if(s %in% c("f","g")) {
		indices <- evidence_source=="claims+"
	}
	if(s=="h") {
		indices <- evidence_source=="claimsP"
	}
	if(s=="i") {
		indices <- evidence_source=="true_positive"
	}
	return(ids[indices])
}

basicmetrics <- function(classification,baseline) {
	baseline_identifier_pos <- c("claims+","claims+long","positive claim, negative nlp","claimsP")
	baseline_identifier_neg <- "claims-"
	true_positives <- classification==1 & baseline %in% baseline_identifier_pos
	false_positives <- classification==0 & baseline %in% baseline_identifier_pos
	true_negatives <- classification==0 & baseline %in% baseline_identifier_neg
	false_negatives <- classification==1 & baseline %in% baseline_identifier_neg
	return(list(true_positives=true_positives,false_positives=false_positives,true_negatives=true_negatives,false_negatives=false_negatives))
}

makediagram <- function(uc2tab,tab,full) {
	# list cohort size for all scenarios
	scenario <- c("a","b","c","d","e","f","g","h","i")
	diagram <- matrix(0, nrow=length(scenario), ncol=4)
	rownames(diagram) <- scenario
	colnames(diagram) <- c("TP","FP","TN","FN")
	for(i in 1:length(scenario)) {
		s <- scenarios(scenario[i],uc2tab$evidence_source,uc2tab$PatID)
		# for scenarios (a) and (h) and (i) copy numbers
		if(scenario[i]=="a") diagram[i,] <- c(0,0,length(s),0)
		else if(scenario[i]=="h") diagram[i,] <- c(length(s),0,0,0)
		else if(scenario[i]=="i") diagram[i,] <- c(0,0,0,length(s))
		else {
			indices <- as.numeric(full[,1]) %in% s
			# list all options appearing in evidence column
			baseline <- full[indices,2]
			classification <- tab[indices,2]
			res <- basicmetrics(classification,baseline)
			diagram[i,] <- c(sum(res$true_positives),sum(res$false_positives),sum(res$true_negatives),sum(res$false_negatives))
		}
	}
	return(diagram)
}

makegroupsizes <- function(uc2tab) {
	evidence_source <- uc2tab$evidence_source
	ids <- uc2tab$PatID
	groupsizes <- c(	sum(evidence_source=="true_negative"),
						sum(evidence_source=="claims-"),
						length(scenarios("d",evidence_source,ids)), length(scenarios("f",evidence_source,ids)),
						sum(evidence_source=="claimsP"), sum(evidence_source=="true_positive")	)
	return(groupsizes)
}

# Lai confidence sequence
lai <- function(n,x,alpha=0.05) {
	f <- function(p) { (n+1)*dbinom(x=x,size=n,prob=p)-alpha }
	if(x<n-0.5) U <- uniroot(f,lower=x/n,upper=1)$root
	else U <- 1
	if(x>0.5) L <- uniroot(f,lower=0,upper=x/n)$root
	else L <- 0
	return(c(L,U))
}

# starting with a Beta(1,1) prior, observing S exceedances among k samples results in a Beta(1+S,1+k-S) posterior
credibleinterval <- function(k,S,alpha=0.05) {
	# get quantiles of Beta posterior
	l <- qbeta(alpha/2,shape1=1+S,shape2=1+k-S)
	u <- qbeta(1-alpha/2,shape1=1+S,shape2=1+k-S)
	return(c(l,u))
}

# return (lower,pointestimate,upper)
triple <- function(x,n) {
# 	temp <- lai(n,x)
	temp <- credibleinterval(n,x)
	return(c(temp[1],x/n,temp[2]))
}

# Shirley's computation
metrics1 <- function(diagram,groupsizes) {
	w <- matrix(0,nrow=9,ncol=3)
	for(i in 1:nrow(w)) {
		if(i==1) w[i,] <- triple(diagram[1,3],sum(diagram[1,]))
		if(i==2) w[i,] <- triple(diagram[2,3],sum(diagram[2,]))
		if(i==3) w[i,] <- triple(diagram[3,4],sum(diagram[3,]))
		if(i==6) w[i,] <- triple(diagram[6,1],sum(diagram[6,]))
		if(i==7) w[i,] <- triple(diagram[7,2],sum(diagram[7,]))
		if(i==8) w[i,] <- triple(diagram[8,1],sum(diagram[8,]))
		if(i==9) w[i,] <- triple(diagram[9,4],sum(diagram[9,]))
	}
	w[is.na(w)] <- 0
	# manual correction: assume weights in (d)+(e) are the same as in (f)+(g)
	w[4:5,] <- w[6:7,]
	g <- groupsizes[c(1,2,2,3,3,4,4,5,6)]
	weighted_groups <- w*g
	# TP,FP,TN,FN
	TP_ <- sum(diagram[c(4,6,8),1])
	FP_ <- sum(diagram[c(5,7),2])
	TP <- colSums(weighted_groups[c(4,6,8),])
	FP <- colSums(weighted_groups[c(5,7),])
	TN <- colSums(weighted_groups[c(1,2),])
	FN <- colSums(weighted_groups[c(3,9),])
	# compute lower, point, upper estimates for ppv,npv,sensitivity,specificity
	# ppv=TP/(TP+FP)
# 	ppv <- c( TP[1]/(TP[3]+FP[3]), TP[2]/(TP[2]+FP[2]), TP[3]/(TP[1]+FP[1]) )
	ppv <- triple(TP_,TP_+FP_)
	# npv=TN/(TN+FN)
	npv <- c( TN[1]/(TN[1]+FN[3]), TN[2]/(TN[2]+FN[2]), TN[3]/(TN[3]+FN[1]) )
	# sensitivity=TP/(TP+FN)
	sensitivity <- c( TP[1]/(TP[1]+FN[3]), TP[2]/(TP[2]+FN[2]), TP[3]/(TP[3]+FN[1]) )
	# specificity=TN/(TN+FP)
	specificity <- c( TN[1]/(TN[1]+FP[3]), TN[2]/(TN[2]+FP[2]), TN[3]/(TN[3]+FP[1]) )
	res <- rbind(ppv,npv,sensitivity,specificity)
	rownames(res) <- c("ppv","npv","sen","spe")
	res[res<0] <- 0
	res[res>1] <- 1
	return(res)
}



# ****************************
# plot
# ****************************

# add region to plot given by lower and upper lines
addRegion <- function(x,l,u,col,transparency=0.3) {
	newcol <- col2rgb(col)/255
	newcol <- rgb(newcol[1],newcol[2],newcol[3],transparency)
	polygon(c(rev(x),x), c(rev(u),l), col=newcol, border=NA)
}

makeplot <- function(fname="deidentify.Rdata",plotall=FALSE,stopCI=c(0.75,0.75),outtab="results.csv") {
	load(fname)
	if(any( tab[,1]!=as.numeric(full[,1]) )) stop("tab and full are inconsistent")
	batches <- tab[,3]
	batches <- sort(unique(batches))
	groupsizes <- makegroupsizes(uc2tab)
	nbatches <- length(batches)
	resPPV <- matrix(0,nrow=nbatches,ncol=3)
	resNPV <- matrix(0,nrow=nbatches,ncol=3)
	resSEN <- matrix(0,nrow=nbatches,ncol=3)
	resSPE <- matrix(0,nrow=nbatches,ncol=3)
	
	# collect IDs per batch
	stopline <- NULL
	for(i in 1:nbatches) {
		indices <- tab[,3] %in% batches[1:i]
		diagram <- makediagram(uc2tab,tab[indices,],full[indices,])
		temp <- metrics1(diagram,groupsizes)
		resPPV[i,] <- temp[1,]
		resNPV[i,] <- temp[2,]
		resSEN[i,] <- temp[3,]
		resSPE[i,] <- temp[4,]
		if(is.null(stopline)) {
			if(resPPV[i,3]<stopCI[1] | resPPV[i,1]>stopCI[2]) {
				stopline <- i
			}
		}
	}
	
	# plot
	x <- 1:nrow(resPPV)
	if(!plotall) {
		plot(x,resPPV[,2],type="l",ylim=c(0,1),xlab="batch number",ylab="PPV")
		addRegion(x,resPPV[,1],resPPV[,3],col="grey")
		abline(h=stopCI,lty=2)
		if(!is.null(stopline)) {
			abline(v=stopline)
			print(stopline)
		}
	}
	else {
		par(mfrow=c(4,1))
		plot(x,resPPV[,2],type="l",ylim=c(0,1),xlab="batch number",ylab="PPV")
		addRegion(x,resPPV[,1],resPPV[,3],col="grey")
		plot(x,resNPV[,2],type="l",ylim=c(0,1),xlab="batch number",ylab="NPV")
		addRegion(x,resNPV[,1],resNPV[,3],col="grey")
		plot(x,resSEN[,2],type="l",ylim=c(0,1),xlab="batch number",ylab="SEN")
		addRegion(x,resSEN[,1],resSEN[,3],col="grey")
		plot(x,resSPE[,2],type="l",ylim=c(0,1),xlab="batch number",ylab="SPE")
		addRegion(x,resSPE[,1],resSPE[,3],col="grey")
	}
	
	# output table with metrics upon stopping and at the end
	restab1 <- rbind(resPPV[stopline,],resNPV[stopline,],resSEN[stopline,],resSPE[stopline,])
	restab2 <- rbind(resPPV[nbatches,],resNPV[nbatches,],resSEN[nbatches,],resSPE[nbatches,])
	restab <- cbind(restab1,restab2)
	rownames(restab) <- c("ppv","npv","sen","spe")
	colnames(restab) <- c("lower","mean","upper","lower","mean","upper")
	write.csv(restab,row.names=TRUE,file=outtab)
}
