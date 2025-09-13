#Libs
  library(matlib)
  library(ggplot2)
  library(ggforce)
# Function Generation
  x <- seq(0,10,0.01) # X Values
  afun <- sin(x+1)+sin(3*x)+2 #Function to be Approximated
  vfun <- sqrt((cos(x)+2)/8) # Function describing variance around Y
  SolutionSpace <- data.frame("X" = x, "YTrue" = afun, "YEst" = afun, "YV" = vfun, "YVar" = afun)
  
  #Plot Function
    a1 <- ggplot(SolutionSpace, aes(X)) + geom_line(aes(y = YTrue), color = 'green', linewidth = 2)
    a2 <- a1  + geom_ribbon(aes(ymin = YTrue-YV, ymax = YTrue+YV), color = "gold", alpha= 0.4 ,fill = "gold" ) 
    a3 <- a2  + geom_ribbon(aes(ymin = YTrue-(2*YV), ymax = YTrue+(2*YV)), color = "gold", alpha = 0.2, fill = "gold")
    print(a3)

  #Kernal Function
    xcorr <- function(a,b){
      return(exp(-(abs(a-b)^2)/2))
    }
    
    
#Sample Generation
  SampleSize <- 5
  N <- 10 #Number of trials to take
  Sel <- sample(c(1:length(x)),SampleSize, replace = FALSE)
  
  #Sample Correlation Matrix acording to Kernal Function
    CorrMatrix <- matrix(nrow = SampleSize, ncol = SampleSize)
    for( i in 1:SampleSize){
      for( j in 1:SampleSize){
        CorrMatrix[i,j] <- xcorr(x[Sel[i]],x[Sel[j]])
      }
    }

#Bayes Opt inital Data
  InvCorrMatrix <- inv(CorrMatrix)
  SampleVals <- vector()
  SampleSD <- vector()
  SampleMatrix <- matrix(nrow = N, ncol = SampleSize)
  
  #Sample of Data from Canidate point, NOT ONE SAMPLE BUT N SAMPELS
    for( i in 1:SampleSize){
      SampleMatrix[,i] <- rnorm(N,mean = afun[Sel[i]], sd = vfun[Sel[i]])
      SampleVals[i] <- mean(SampleMatrix[,i])
      SampleSD[i] <- sd(SampleMatrix[,i])
    }
  
  #Generate Baysian Approximation of the Function and the Variance
    for(i in 1:length(x)){
      PointCorr <- c(1:SampleSize)
      for( j in 1:SampleSize){
       PointCorr[j] <- xcorr(x[i],x[Sel[j]])
      }
      PointCorrTrans <- t(PointCorr)
      SolutionSpace$YEst[i]<-   PointCorrTrans %*% InvCorrMatrix %*% SampleVals # Estimated Mean
      SolutionSpace$YVar[i] <- ((PointCorrTrans) %*% InvCorrMatrix %*% SampleSD) # Estimated Variance
      SolutionSpace$YMVar[i] <- ((-PointCorrTrans) %*% InvCorrMatrix %*% PointCorr) + xcorr(x[i],x[i]) # Uncertinaity of Mean
    }
  
#Plot Initial
  p1 <-  ggplot(SolutionSpace, aes(X))+ geom_line(aes(y = YEst), color = 'blue', linewidth = 2) # Estimated Mean
  p2 <- p1  #+ geom_ribbon(aes(ymin = YEst-YVar, ymax = YEst+YVar), color = "red", alpha = 0.4, fill = 'red') 
  p3 <- p2  + geom_line(aes(y = YTrue), color = 'green', linewidth = 2)#+ geom_ribbon(aes(ymin = YEst-(2*YVar), ymax = YEst+(2*YVar)), color = "red", alpha = 0.2, fill = 'red') + + geom_ribbon(aes(ymin = YTrue-YV, ymax = YTrue+YV), color = "gold", alpha= 0.4 ,fill = "gold" ) + geom_ribbon(aes(ymin = YTrue-(2*YV), ymax = YTrue+(2*YV)), color = "gold", alpha = 0.2, fill = "gold") 
  for(i in 1:length(Sel)){
    p3 <- p3 + annotate("point", x = x[Sel[i]], y = SampleVals[i], col = "black", size = 3) 
  }
  p4 <- p3 + geom_ribbon(aes(ymin = YEst - YMVar, ymax = YEst+(2*YMVar)), color = "grey", alpha = 0.2, fill = 'grey')
  print(p4)

  
  
  
########################################################################################################################
#################################### Add Points: Basically a Different Script ##########################################
########################################################################################################################

#Acquisition Function: Selection Method for reducing uncertainty, not Optimization
  SolutionSpace$AcqFun <- SolutionSpace$YEst + (2*SolutionSpace$YMVar)
  CanidateAdress <- which(SolutionSpace$YMVar == max(SolutionSpace$YMVar))
  CanidatePoint <- SolutionSpace$X[ CanidateAdress]
  
  p4+geom_vline(xintercept = CanidatePoint, color = "black", linetype = "dashed", linewidth = 1) # Adds line to p4

#Collection of Sample for Canidate Point
  Sel[length(Sel) +1 ] <- CanidateAdress
  SampleMatrix <- cbind(SampleMatrix,rnorm(N,mean = afun[CanidateAdress], sd = vfun[CanidateAdress]))
  SampleVals[length(SampleMatrix[1,])] <- mean(SampleMatrix[,length(SampleMatrix[1,])])
  SampleSD[length(SampleMatrix[1,])] <- sd(SampleMatrix[,length(SampleMatrix[1,])])

  
#Optimization with New Point
  CorrMatrix <- matrix(nrow = length(Sel), ncol = length(Sel))
  for( i in 1:length(Sel)){
    for( j in 1:length(Sel)){
      CorrMatrix[i,j] <- xcorr(x[Sel[i]],x[Sel[j]])
    }
  }
  InvCorrMatrix <- inv(CorrMatrix)


  for(i in 1:length(x)){
    PointCorr <- c(1:length(Sel))
    for( j in 1:length(Sel)){
      PointCorr[j] <- xcorr(x[i],x[Sel[j]])
    }
    PointCorrTrans <- t(PointCorr)
    SolutionSpace$YEst[i]<-   PointCorrTrans %*% InvCorrMatrix %*% SampleVals
    SolutionSpace$YVar[i] <- ((PointCorrTrans) %*% InvCorrMatrix %*% SampleSD)
    SolutionSpace$YMVar[i] <- ((-PointCorrTrans) %*% InvCorrMatrix %*% PointCorr) + xcorr(x[i],x[i])
  }
  
  
  
  
p1 <-  ggplot(SolutionSpace, aes(X))+ geom_line(aes(y = YEst), color = 'blue', linewidth = 2)
p2 <- p1  + geom_ribbon(aes(ymin = YEst-YVar, ymax = YEst+YVar), color = "red", alpha = 0.4, fill = 'red') 
p3 <- p2 + geom_line(aes(y = YTrue), color = 'green', linewidth = 2) + geom_ribbon(aes(ymin = YEst-(2*YVar), ymax = YEst+(2*YVar)), color = "red", alpha = 0.2, fill = 'red')+ geom_ribbon(aes(ymin = YTrue-YV, ymax = YTrue+YV), color = "gold", alpha= 0.4 ,fill = "gold" ) + geom_ribbon(aes(ymin = YTrue-(2*YV), ymax = YTrue+(2*YV)), color = "gold", alpha = 0.2, fill = "gold") 
for(i in 1:(length(Sel)-1)){
  p3 <- p3 + annotate("point", x = x[Sel[i]], y = SampleVals[i], col = "black", size = 3) 
}
p3 <- p3 + annotate("point", x = x[Sel[length(Sel)]], y = SampleVals[length(SampleVals)], col = "orange", size = 5) 
p4 <- p3 + geom_ribbon(aes(ymin = YEst - YMVar, ymax = YEst+(YMVar)), color = "grey", alpha = 0.2, fill = 'grey')
print(p4+geom_vline(xintercept = CanidatePoint, color = "black", linetype = "dashed", linewidth = 1))

SolutionSpace$AcqFun <- SolutionSpace$YEst + (2*SolutionSpace$YMVar)
CanidateAdress <- which(SolutionSpace$YMVar == max(SolutionSpace$YMVar))
CanidatePoint <- SolutionSpace$X[ CanidateAdress]

p4+geom_vline(xintercept = CanidatePoint, color = "black", linetype = "dashed", linewidth = 1)
