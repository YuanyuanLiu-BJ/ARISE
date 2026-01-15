

baseline_stat = function(dat, dig=1, na=FALSE)
{
	n = nrow(dat)

	age.stat = stat_conti(dat$age, dig, na, topic="Age")
	gender.stat = stat_count(dat$gender, order=0, n=n, dig=dig, topic="Gender")
	hypertension.stat = stat_count(dat$hypertension, order=1, n=n, dig=dig, topic="Hypertension")
	hypercholesterolaemia.stat = stat_count(dat$hypercholesterolaemia, order=1, n=n, dig=dig, topic="Hypercholesterolaemia")
	diabetes.stat = stat_count(dat$diabetes, order=1, n=n, dig=dig, topic="Diabetes")
	stroke.stat = stat_count(dat$stroke, order=1, n=n, dig=dig, topic="Stroke")
	heart.disease.stat = stat_count(dat$heart.disease, order=1, n=n, dig=dig, topic="heart.disease")
	smoke.stat = stat_count(dat$smoke, order=1, n=n, dig=dig, topic="Smoke")
	systolic.stat = stat_conti(dat$systolic, dig, na, topic="Systolic")
	diatolic.stat = stat_conti(dat$diatolic, dig, na, topic="Diatolic")
	blood.stat = stat_conti(dat$blood, dig, na, topic="Blood")
	mRS.stat = stat_conti(dat$mRS, dig, na, topic="mRS")
	ASPECTS.stat = stat_conti(dat$ASPECTS, dig, na, topic="ASPECTS")
	ASPECTS.cat.stat = stat_count(dat$ASPECTS.cat, order=1, n=n, dig=dig, topic="ASPECTS.cat")
	NHISS.stat = stat_conti(dat$NHISS, dig, na, topic="NHISS")
	occlusion.stat = stat_count(dat$occlusion, order=1:4, n=n, dig=dig, topic="occlusion")
	TOAST.stat = stat_count(dat$TOAST, order=1:5, n=n, dig=dig, topic="TOAST")
	admission.stat = stat_conti(dat$admission, dig, na, topic="admission")
	thrombolysis.stat = stat_count(dat$thrombolysis, order=1, n=n, dig=dig, topic="thrombolysis")
	mTICI.stat = stat_count(dat$mTICI, order=1, n=n, dig=dig, topic="mTICI")
	time.stat = stat_conti(dat$time, dig, na, topic="time")
	drug.stat = stat_conti(dat$drug, dig, na, topic="drug")
	arterial.stat = stat_conti(dat$arterial, dig, na, topic="arterial")

	stats = c(n, age.stat[1], gender.stat, "", hypertension.stat, hypercholesterolaemia.stat,diabetes.stat,
			stroke.stat, heart.disease.stat, smoke.stat, "", systolic.stat[2], diatolic.stat[2],
			blood.stat[2], mRS.stat[2], "", ASPECTS.stat[2], ASPECTS.cat.stat, NHISS.stat[2], 
			"", occlusion.stat, "", TOAST.stat, admission.stat[2], thrombolysis.stat, mTICI.stat,
			time.stat[2], drug.stat[2], arterial.stat[2])
	return(stats)
}


stat_count = function(seq, order, n, dig=1, topic=NULL)
{
	seq = seq[!is.na(seq)]
	n = length(seq)

	if( length(order)>1 ){
		seq.no = table(factor(seq, levels=order))
	}else{
		seq.no = sum(seq==order, na.rm=TRUE)
	}
	seq.rate = round(seq.no / n * 100, dig=dig)

	res = NULL
	for(i in 1:length(seq.no)) res = c(res, paste0(seq.no[i], " (", sprintf(paste0("%.", dig, "f%%"), seq.rate[i]), ")"))
	names(res) = paste0(topic, "-", order, "-No(%)")

	return(res)
}


stat_conti = function(seq, dig=1, na=FALSE, topic=NULL)
{
	seq.mid = round(median(seq, na.rm=TRUE), dig=dig)
	seq.quats = round(quantile(seq, probs=c(0.25, 0.75), na.rm=TRUE), dig=dig)
	seq.mean = round(mean(seq, na.rm=TRUE), dig=dig)
	seq.sd = round(sd(seq, na.rm=TRUE), dig=dig)
	if( na ){
		seq.na = sum(is.na(seq))
		res = c(seq.mid, seq.quats, seq.mean, seq.sd, seq.na)
		names(res) = c(paste0(topic, "-Median"), paste0(topic, "-25%"), paste0(topic, "-75%"), 
						paste0(topic, "-Mean"), paste0(topic, "-SD"), paste0(topic, "-#NA"))
	}else{
		res = c(paste0(sprintf(paste0("%.", dig, "f"), seq.mean), " (", sprintf(paste0("%.", dig, "f"), seq.sd), ")"), paste0(sprintf(paste0("%.", dig, "f"), seq.mid), " (", sprintf(paste0("%.", dig, "f"), seq.quats[1]), "-", sprintf(paste0("%.", dig, "f"), seq.quats[2]), ")"))
		names(res) = c(paste0(topic, "-Mean(SD)"), paste0(topic, "-Median(IQR)"))
	}

	return(res)
}


modeling = function(dat, treat.code, dig.R=2, dig.P=3, IPTW=TRUE)
{
	control.code = ifelse(treat.code==1, 0, 1)

	n.treat = sum(dat$group_id==treat.code, na.rm=TRUE)
	n.control = sum(dat$group_id==control.code, na.rm=TRUE)
	print(sprintf("RIC: n=%d, Sham-RIC: n=%d", n.treat, n.control))

	res = NULL
	empty.line = rep("", 8+2)
	for(col in 5:ncol(dat))
	{
		if( col %in% (c(2,3,5,7:9)+4) ){
			res.cur = inner_modeling(dat, col, treat.code, n.treat, n.control, "count", "RR", dig=dig.R, dig.R=dig.R, dig.P=dig.P)
		}else if( col %in% (c(1,4,6,10)+4) ){
			res.cur = inner_modeling(dat, col, treat.code, n.treat, n.control, "conti", "MD", dig=dig.R, dig.R=dig.R, dig.P=dig.P)
		}else{
			res.cur = inner_modeling(dat, col, treat.code, n.treat, n.control, "conti", "WR", dig=dig.R, dig.R=dig.R, dig.P=dig.P, IPTW=IPTW)
		}
	
		res = rbind(res, res.cur)
		if( col %in% (1+4)) res = rbind(res, empty.line)
	}

	return(res)
}


modeling.binary = function(dat, treat.code, dig.R=2, dig.P=3)
{
	control.code = ifelse(treat.code==1, 0, 1)

	n.treat = sum(dat$group_id==treat.code, na.rm=TRUE)
	n.control = sum(dat$group_id==control.code, na.rm=TRUE)
	print(sprintf("RIC: n=%d, Sham-RIC: n=%d", n.treat, n.control))

	res = NULL
	empty.line = rep("", 8)
	for(col in 5:ncol(dat))
	{
		res.cur = inner_modeling(dat, col, treat.code, n.treat, n.control, "count", "RR", dig=dig.R, dig.R=dig.R, dig.P=dig.P)
		res = rbind(res, res.cur)
	}

	return(res)
}


modeling.supp = function(dat, treat.code, dig.R=2, dig.P=3, imputed=FALSE)
{
	control.code = ifelse(treat.code==1, 0, 1)

	n.treat = sum(dat$group_id==treat.code, na.rm=TRUE)
	n.control = sum(dat$group_id==control.code, na.rm=TRUE)
	print(sprintf("RIC: n=%d, Sham-RIC: n=%d", n.treat, n.control))

	res = NULL
	empty.line = rep("", 8)
	for(col in 5:ncol(dat))
	{
		res.cur = inner_modeling(dat, col, treat.code, n.treat, n.control, "conti", "MD", dig=dig.R, dig.R=dig.R, dig.P=dig.P, imputed=imputed)
		res = rbind(res, res.cur)
	}


	return(res)
}


inner_modeling = function(dat, col, treat.code=1, n.treat, n.control, stat.type="conti", type="MD",
				dig=2, dig.R=2, dig.P=3, IPTW=TRUE, imputed=TRUE)
{
	control.code = ifelse(treat.code==1, 0, 1)
	dt = dat[,c(1:4, col)]
	colnames(dt)[ncol(dt)] = "y"

	if( stat.type=="count" ){
		y.treat.stat = stat_count(dt$y[dt$group_id==treat.code], order=1, n=n.treat, dig=dig)
		y.control.stat = stat_count(dt$y[dt$group_id==control.code], order=1, n=n.control, dig=dig)
	}else{
		y.treat.stat = stat_conti(dt$y[dt$group_id==treat.code], dig=dig)[2]
		y.control.stat = stat_conti(dt$y[dt$group_id==control.code], dig=dig)[2]
	}
	y.treat.missing = sum(is.na(dt$y[dt$group_id==treat.code]))
	y.control.missing = sum(is.na(dt$y[dt$group_id==control.code]))
	
	if( col==5 & imputed ){
		set.seed(147)
		dt.mi = mice(dt, m=5, printFlag=FALSE, print=FALSE)
		dt[is.na(dt$y),]$y = dt.mi$imp$y[,1]
	}

	# complete cases for modeling
	flag = 0
	dt = dt[complete.cases(dt),]
	if( type=="RR" ){
		res.list = compute_RR(dt)
	}else if( type=="WR" ){
		res.list = compute_WR(dt, IPTW=IPTW)
	}else if( type=="MD" ){
		# check normality assumption for the residual
		fit = lm(y~., data=dt)
		# Run the Shapiro-Wilk Test
		res.norm = shapiro.test(resid(fit))
		pval.norm.test = res.norm$p.value
	
		if( pval.norm.test>0.05 ){
			# normality assumption is met
			res.list = compute_LM(dt)
		}else{
			res.list.MR = compute_MR(dt)
			res.list.WR = compute_WR(dt, IPTW=IPTW)
			flag = 1
		}
	}

	if( flag==1 ){
		# median difference
		res.ratio=res.list.MR$res.ratio;pval=res.list.MR$pval;res.ratio.adj=res.list.MR$res.ratio.adj;pval.adj=res.list.MR$pval.adj
		diff = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
		pval = sprintf(paste0("%.", dig.P, "f"), pval)
		diff.adj = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio.adj[1], res.ratio.adj[2], res.ratio.adj[3])
		pval.adj = sprintf(paste0("%.", dig.P, "f"), pval.adj)
		res.MR = c(y.treat.stat, y.control.stat, "", diff, pval, "", diff.adj, pval.adj, y.treat.missing, y.control.missing)

		# Win ratio
		res.ratio=res.list.WR$res.ratio;pval=res.list.WR$pval;res.ratio.adj=res.list.WR$res.ratio.adj;pval.adj=res.list.WR$pval.adj
		diff = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
		pval = sprintf(paste0("%.", dig.P, "f"), pval)
		diff.adj = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio.adj[1], res.ratio.adj[2], res.ratio.adj[3])
		pval.adj = sprintf(paste0("%.", dig.P, "f"), pval.adj)
		res.WR = c(y.treat.stat, y.control.stat, "", diff, pval, "", diff.adj, pval.adj, y.treat.missing, y.control.missing)
		
		res = rbind(res.MR, res.WR)
	}else{
		res.ratio=res.list$res.ratio;pval=res.list$pval;res.ratio.adj=res.list$res.ratio.adj;pval.adj=res.list$pval.adj
		diff = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
		pval = sprintf(paste0("%.", dig.P, "f"), pval)
		diff.adj = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio.adj[1], res.ratio.adj[2], res.ratio.adj[3])
		pval.adj = sprintf(paste0("%.", dig.P, "f"), pval.adj)
	
		res = c(y.treat.stat, y.control.stat, "", diff, pval, "", diff.adj, pval.adj, y.treat.missing, y.control.missing)
	}

	return(res)
}


compute_RR = function(dt)
{
	# no adjustment
	coefs = rqlm(y~group_id, data=dt, family=poisson, eform=TRUE)
	coef.res = coefs[which(rownames(coefs)=="group_id"),]
	res.ratio = coef.res[-c(2,5)]
	pval = coef.res[5]

	# with adjustment
	coefs = rqlm(y~., data=dt, family=poisson, eform=TRUE)
	coef.res = coefs[which(rownames(coefs)=="group_id"),]
	res.ratio.adj = coef.res[-c(2,5)]
	pval.adj = coef.res[5]

	res.list = list(res.ratio=res.ratio, pval=pval, res.ratio.adj=res.ratio.adj, pval.adj=pval.adj)
	return(res.list)
}


compute_WR = function(dt, IPTW=TRUE)
{
	# no adjustment
	dat.tmp = dt[,c(1,5)]
	colnames(dat.tmp) = c("arm", "Y_1")
	res.wr = win.stat(data=dat.tmp, ep_type="continuous", arm.name = c("1","0"),
			tau=0, priority=c(1), alpha=0.05, digit=5, stratum.weight="unstratified",
			pvalue="two-sided", summary.print=FALSE)
	res.ratio = res.wr$Win_statistic$Win_Ratio
	pval = res.wr$p_value[1]

	# with adjustment
	dat.tmp = dt[,c(1,5)]
	colnames(dat.tmp) = c("arm", "Y_1")
	stratum = apply(dt[,c(2:4)], 1, function(x)x[1]*2^0+x[2]*2^1+x[3]*2^2)
	dat.tmp = data.frame(id=1:nrow(dat.tmp), stratum=stratum, dat.tmp)
	if( IPTW ){
		dat.PS = dt[,1:4]
		ps.fit = glm(group_id~., data=dat.PS, family=binomial)
		ps = predict(ps.fit, type="response")
		iptw = ifelse(dat.PS$group_id==1, 1/ps, 1/(1-ps))
		res.wr = win.stat(data=dat.tmp, ep_type="continuous", iptw.weight=iptw, 
				arm.name=c("1","0"),tau=0, priority=c(1), alpha=0.05, digit=5,
				method="iptw", stratum.weight="equal", pvalue="two-sided", 
				summary.print=FALSE)
	}else{
		res.wr = win.stat(data=dat.tmp, ep_type="continuous", arm.name = c("1","0"),
				tau=0, priority=c(1), alpha=0.05, digit=5, stratum.weight="wt.stratum1",
				pvalue="two-sided", summary.print=FALSE)
	}
	res.ratio.adj = res.wr$Win_statistic$Win_Ratio
	pval.adj = res.wr$p_value[1]

	res.list = list(res.ratio=res.ratio, pval=pval, res.ratio.adj=res.ratio.adj, pval.adj=pval.adj)
	return(res.list)
}


compute_LM = function(dt)
{
	# no adjustment
	fit = lm(y~group_id, data=dt)
	diff = coef(fit)["group_id"]
	conf = confint(fit)["group_id", ]
	res.ratio = c(diff, conf)
	pval = summary(fit)$coefficients["group_id", "Pr(>|t|)"]

	# with adjustment
	fit = lm(y~., data=dt)
	diff = coef(fit)["group_id"]
	conf = confint(fit)["group_id", ]
	res.ratio.adj = c(diff, conf)
	pval.adj = summary(fit)$coefficients["group_id", "Pr(>|t|)"]

	res.list = list(res.ratio=res.ratio, pval=pval, res.ratio.adj=res.ratio.adj, pval.adj=pval.adj)
	return(res.list)
}


compute_MR = function(dt, method="fn", se="iid")
{
	# no adjustment
	fit = rq(y~group_id, tau=0.5, data=dt, method=method)
	res.ratio = summary(fit)$coefficients["group_id",]
	pval = summary(fit, se=se)$coefficients["group_id", "Pr(>|t|)"]

	# with adjustment
	fit = rq(y~., tau=0.5, data=dt, method=method)
	res.ratio.adj = summary(fit)$coefficients["group_id",]
	pval.adj = summary(fit, se=se)$coefficients["group_id", "Pr(>|t|)"]

	res.list = list(res.ratio=res.ratio, pval=pval, res.ratio.adj=res.ratio.adj, pval.adj=pval.adj)
	return(res.list)
}


event = function(dat, treat.code, dig=1)
{
	control.code = ifelse(treat.code==1, 0, 1)
	n.treat = sum(dat$group_id==treat.code)
	n.control = sum(dat$group_id==control.code)

	res = NULL
	for( col in 2:ncol(dat) )
	{
		y = dat[,col]
		treat.stat = stat_count(y[dat$group_id==treat.code], order=1, n=n.treat, dig=dig)
		control.stat = stat_count(y[dat$group_id==control.code], order=1, n=n.control, dig=dig)

		res = rbind(res, c(treat.stat, control.stat))
	}

	return(res)
}


subgroup = function(dat, X, treat.code, dig=1, dig.R=2, dig.P=3, overall=FALSE)
{
	control.code = ifelse(treat.code==1, 0, 1)

	res.MD <- res.WR <- NULL
	for(col in 3:ncol(dat))
	{
		top.code = 0
		res.cur.MD = subgroup_inner_MD(dat, col, X, top.code, dig, dig.R, dig.P)
		res.cur.WR = subgroup_inner_WR(dat, col, X, top.code, dig, dig.R, dig.P)
		res.MD = rbind(res.MD, res.cur.MD)
		res.WR = rbind(res.WR, res.cur.WR)
	}

	if( overall ){
		stat.overall = stat_event(dt, treat.code, dig=dig)
		X.cur=X;method="br";se="boot"
		SUMs = apply(dt[,tail(1:ncol(dt),3)], 2, sum)
		if( any(SUMs %in% c(0,nrow(dt))) )
		{
			formula = as.formula(paste0(c("infarct~group_id", setdiff(colnames(X.cur), names(SUMs)[SUMs %in% c(0,nrow(dt.top))] )), collapse="+"))
		}else{
			formula = as.formula(paste0(c("infarct~group_id", colnames(X.cur)), collapse="+"))
		}
		fit = rq(formula, tau=0.5, data=dt, method=method)
		res.ratio = summary(fit)$coefficients["group_id",]
		diff.overall = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
		res.overall.MD = c(stat.overall, diff.overall, "")

		res = rbind(res.MD, res.overall.MD, "", res.WR)
	}else{
		res = rbind(res.MD, "", res.WR)
	}


	return(res)
}


subgroup_inner_MD = function(dat, col, X, top.code=0, dig=1, dig.R=2, dig.P=3, method="br", se="boot")
{
	var.cur = colnames(dat)[col]
	if( var.cur %in% colnames(X) ){
		X.cur = X[,-which(colnames(X)==var.cur)]
	}else{
		X.cur = X
	}
	formula = as.formula(paste0(c("infarct~group_id", colnames(X.cur)), collapse="+"))
	formula.int = as.formula(paste0(c("infarct~group_id", colnames(X.cur), paste0("group_id*", var.cur)), collapse="+"))
	dt = cbind(dat[,c(1,2,col)], X.cur)
	top.idx = which(dt[,3]==top.code)

	# P-value for interaction
	fit = rq(formula.int, tau=0.5, data=dt)
	coef.int = summary(fit, se="boot")$coefficients
	p.int = sprintf(paste0("%.", dig.P, "f"), coef.int[nrow(coef.int), "Pr(>|t|)"])
	p.int = c(rep("",4), p.int)

	# event stat and MD for each subgroup
	## top line
	dt.top = dt[top.idx,]
	stat.top = stat_event(dt.top, treat.code, dig=dig)
	SUMs = apply(dt.top[,tail(1:ncol(dt.top),3)], 2, sum)
	if( any(SUMs %in% c(0,nrow(dt.top))) )
	{
		formula.top = as.formula(paste0(c("infarct~group_id", setdiff(colnames(X.cur), names(SUMs)[SUMs %in% c(0,nrow(dt.top))] )), collapse="+"))
	}else{
		formula.top = formula
	}
	fit = rq(formula.top, tau=0.5, data=dt.top, method=method)
	res.ratio = summary(fit)$coefficients["group_id",]
	diff.top = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
	res.top = c(stat.top, diff.top, "")

	## bottom line
	dt.bottom = dt[-top.idx,]
	stat.bottom = stat_event(dt.bottom, treat.code, dig=dig)
	SUMs = apply(dt.bottom[,tail(1:ncol(dt.bottom),3)], 2, sum)
	if( any(SUMs %in% c(0,nrow(dt.bottom))) )
	{
		formula.bottom = as.formula(paste0(c("infarct~group_id", setdiff(colnames(X.cur), names(SUMs)[SUMs %in% c(0,nrow(dt.bottom))] )), collapse="+"))
	}else{
		formula.bottom = formula
	}
	fit = rq(formula.bottom, tau=0.5, data=dt.bottom, method=method)
	res.ratio = summary(fit)$coefficients["group_id",]
	diff.bottom = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
	res.bottom = c(stat.bottom, diff.bottom, "")

	# merge results
	res = rbind(p.int, res.top, res.bottom)
	rownames(res) = c(var.cur, paste0(var.cur, "-",top.code), paste0(var.cur, "-", 1-top.code))

	return(res)
}


subgroup_inner_WR = function(dat, col, X, top.code=0, dig=1, dig.R=2, dig.P=3)
{
	var.cur = colnames(dat)[col]
	if( var.cur %in% colnames(X) ){
		X.cur = X[,-which(colnames(X)==var.cur)]
	}else{
		X.cur = X
	}
	formula = as.formula(paste0(c("infarct~group_id", colnames(X.cur)), collapse="+"))
	formula.int = as.formula(paste0(c("infarct~group_id", colnames(X.cur), paste0("group_id*", var.cur)), collapse="+"))
	dt = cbind(dat[,c(1,2,col)], X.cur)
	top.idx = which(dt[,3]==top.code)

	# P-value for interaction
	fit = rq(formula.int, tau=0.5, data=dt)
	coef.int = summary(fit, se="boot")$coefficients
	p.int = sprintf(paste0("%.", dig.P, "f"), coef.int[nrow(coef.int), "Pr(>|t|)"])
	p.int = c(rep("",4), p.int)

	# event stat and MD for each subgroup
	## top line
	dt.top = dt[top.idx,]
	stat.top = stat_event(dt.top, treat.code, dig=dig.R)
	dat.tmp = dt.top[,c(1,2)]
	colnames(dat.tmp) = c("arm", "Y_1")
	stratum = apply(dt.top[,c(3:5)], 1, function(x)x[1]*2^0+x[2]*2^1+x[3]*2^2)
	dat.tmp = data.frame(id=1:nrow(dat.tmp), stratum=as.numeric(as.factor(stratum)), dat.tmp)
	dat.PS = dt.top[,-2]
	ps.fit = glm(group_id~., data=dat.PS, family=binomial)
	ps = predict(ps.fit, type="response")
	iptw = ifelse(dat.PS$group_id==1, 1/ps, 1/(1-ps))
	res.wr = win.stat(data=dat.tmp, ep_type="continuous", iptw.weight=iptw, 
			arm.name=c("1","0"),tau=0, priority=c(1), alpha=0.05, digit=5,
			method="iptw", stratum.weight="equal", pvalue="two-sided", 
			summary.print=FALSE)
	res.ratio = res.wr$Win_statistic$Win_Ratio
	diff.top = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
	res.top = c(stat.top, diff.top, "")

	## bottom line
	dt.bottom = dt[-top.idx,]
	stat.bottom = stat_event(dt.bottom, treat.code, dig=dig.R)
	dat.tmp = dt.bottom[,c(1,2)]
	colnames(dat.tmp) = c("arm", "Y_1")
	stratum = apply(dt.bottom[,c(3:5)], 1, function(x)x[1]*2^0+x[2]*2^1+x[3]*2^2)
	dat.tmp = data.frame(id=1:nrow(dat.tmp), stratum=as.numeric(as.factor(stratum)), dat.tmp)
	dat.PS = dt.bottom[,-2]
	ps.fit = glm(group_id~., data=dat.PS, family=binomial)
	ps = predict(ps.fit, type="response")
	iptw = ifelse(dat.PS$group_id==1, 1/ps, 1/(1-ps))
	res.wr = tryCatch(
		{
			win.stat(data=dat.tmp, ep_type="continuous", iptw.weight=iptw, 
				arm.name=c("1","0"),tau=0, priority=c(1), alpha=0.05, digit=5,
				method="iptw", stratum.weight="equal", pvalue="two-sided", 
				summary.print=FALSE)
		}, error=function(cond){
			win.stat(data=dat.tmp, ep_type="continuous", iptw.weight=iptw, 
				arm.name=c("1","0"),tau=0, priority=c(1), alpha=0.05, digit=5,
				method="iptw", stratum.weight="unstratified", pvalue="two-sided", 
				summary.print=FALSE)
		}
	)
	res.ratio = res.wr$Win_statistic$Win_Ratio
	diff.bottom = sprintf(paste0("%.", dig.R, "f (%.", dig.R, "f to %.", dig.R, "f)"), res.ratio[1], res.ratio[2], res.ratio[3])
	res.bottom = c(stat.bottom, diff.bottom, "")

	# merge results
	res = rbind(p.int, res.top, res.bottom)
	rownames(res) = c(var.cur, paste0(var.cur, "-",top.code), paste0(var.cur, "-", 1-top.code))

	return(res)
}


stat_event = function(dat, treat.code, dig=1)
{
	control.code = ifelse(treat.code==1, 0, 1)

	n = nrow(dat)
	treat.stat = stat_conti(dat$infarct[dat$group_id==treat.code], dig=dig)[2]
	control.stat = stat_conti(dat$infarct[dat$group_id==control.code], dig=dig)[2]
	res_stat = c(n, treat.stat, control.stat)

	return(res_stat)
}


CI_reform = function(x, dig.HR=2)
{
	y = unlist(strsplit(x, split="\\(|\\)|\\-"))
	res = paste0(sprintf(paste0("%.", dig.HR, "f"), as.numeric(y[1])), " (", sprintf(paste0("%.", dig.HR, "f"), as.numeric(y[2])), "-", sprintf(paste0("%.", dig.HR, "f"), as.numeric(y[3])), ")" )

	return(res)
}


rate_reform = function(x, dig.d=4, dig.f=1, spacing=FALSE)
{
	y = as.numeric(unlist(strsplit(x, split="/|\\(|\\)")))

	if( spacing ){
		res = paste0(sprintf(paste0("%", dig.d, "d"), y[1]), "/", y[2], " (", sprintf(paste0("%.", dig.f, "f"), y[3]), ")")
	}else{
		res = paste0(y[1], "/", y[2], " (", sprintf(paste0("%.", dig.f, "f"), y[3]), ")")
	}

	return(res)
}


head_round = function(x, dig=2, dig.return=FALSE)
{
	x = as.numeric(x)
	head.dig = which(unlist(strsplit(as.character(x),""))[-c(1:2)]!="0")[1]-1
	if( dig.return ){
		return(head.dig+dig)
	}else{
		x = round(x, dig=head.dig+dig)
		return(x)
	}
}


plot_subgroup_tree = function(res, dig.P=4, dig.HR=2, dig.d=4, dig.d.rate=4, dig.f=1, 
				reform=TRUE, x.ticks=c(0.5, 0.75, 1, 1.5, 2), dig.P.show=2, lwd=2)
{

CIs = t(sapply(res[,4], function(x){
			if(x==""){
				return(rep(NA,3))
			}else{
				return(as.numeric(unlist(strsplit(x, split="\\(|\\)|to"))))
			}
		}))
CIs = rbind(rep(NA, 3), rep(NA, 3), CIs)

if( reform ){
	reform.res = NULL
	reform.res = cbind(reform.res, res[,1])
	reform.res = cbind(reform.res, sapply(res[,2], function(x){ifelse(x=="", "", rate_reform(x, dig.f=dig.f))}))
	reform.res = cbind(reform.res, sapply(res[,3], function(x){ifelse(x=="", "", rate_reform(x, dig.f=dig.f))}))
	reform.res = cbind(reform.res, sapply(res[,4], function(x){ifelse(x=="", "", CI_reform(x, dig.HR))}))
	#reform.res = cbind(reform.res, sapply(res[,5], function(x){ifelse(x=="", "", sprintf(paste0("%.", head_round(x, dig=dig.P.show, dig.return=TRUE), "f"), as.numeric(x)))}))
	reform.res = cbind(reform.res, sapply(res[,5], function(x){ifelse(x=="", "", sprintf(paste0("%.", dig.P.show, "f"), as.numeric(x)))}))
}else{
	reform.res = res
}

rown.1 = c("Number of", "Albumin group", "Placebo group", "Median Difference", "Interaction")
rown.2 = c("Subjects", "Median (IQR)", "Median (IQR)", "(95% CI)", "P value")
res.df = rbind(rown.1, rown.2, reform.res)
varnames = c("Subgroup", "", 
		"Age (years)", "≤60", ">60", 
		"Sex", "Male", "Female", 
		"NIHSS score at baseline", "6-14", "≥15", 
		"Intravenous thrombolysis", "No", "Yes", 
		"Ischemic-core volume", "<70", "≥70",
		"Overall")

df = data.frame(var=varnames, res.df, mean=CIs[,1], lower=CIs[,2], upper=CIs[,3])
colnames(df) = c("var", "N", "treat", "control", "MD", "pvalue", "mean", "lower", "upper")

tabletext <- cbind(c(df$var), 
                    c(df$N), 
                    c(df$treat), 
                    c(df$control), 
			  c(df$MD),
                    c(df$pvalue))
bolds = rep(FALSE, length(varnames))
bolds[c(1,2, seq(3, length(varnames), by=3))] = TRUE
bolds[length(bolds)] = FALSE

forestplot(
	labeltext=tabletext,
	mean=df$mean, 
	lower=df$lower,
	upper=df$upper,
	is.summary=bolds, 
	align=c("l", rep("c", 5)),

	xlab="Albumin group better                  Placebo group better",
	cex=2, 
	lineheight = "auto", 
	colgap=unit(6,"mm"), 
	boxsize=0.3, 
	lwd.ci=lwd, 

	col=fpColors(box="black", lines="black", zero="gray50"),

	xticks=x.ticks, 
	lwd.xaxis=lwd, 
	xlog=FALSE,
	clip=c(min(x.ticks), max(x.ticks)),

	ci.vertices=TRUE, ci.vertices.height=0.1, #是否在95%CI两头添加箭头# #箭头的长短#
	lty.ci=1, lwd.zero=lwd,
	graph.pos=5, 
	fn.ci_norm=fpDrawNormalCI, 
	txt_gp=fpTxtGp(
		ticks = gpar(cex = 1.2), 
		xlab = gpar(cex = 1),  
		label = gpar(cex = 1.2)),  
	hrzl_lines=list("3"=gpar(lwd=lwd, col="black")),
	new_page = getOption("forestplot_new_page", FALSE)
)
}




