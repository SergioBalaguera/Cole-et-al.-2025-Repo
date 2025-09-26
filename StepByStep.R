#######################################################################X
##############   Argentine Black and White Tegu          ##############X
##############   Body condition analysis                 ##############X
##############   Created by: Jenna Cole                  ##############X
##############   Modified by Sergio A. Balaguera-Reina   ##############X
##############   Last day modified: Sep 26th, 2025        #############X
#######################################################################X

rm(list = ls())
dev.off()

#Libraries----
library(tidyverse)
library(MASS)
library(Boruta)
library(mgcv)
library(gratia)
library(marginaleffects)
library(patchwork)

#### 1. Calling and exploring invasive data----
tegu.data <- read.csv("tegu.data.csv")

hist(tegu.data$fulton, breaks=100, main="Fulton's K")
abline(v=2.77, col="red",lwd=2)

hist(tegu.data$Intake.SVL, breaks=100, main="Tegu SVL")#histogram of SVL data
abline(v=30, col="red",lwd=2)##Verticle line at svl = 30, cutoff for adult size class

#All
tegu.data %>% 
  group_by(Analysis.Sex) %>%
  summarise(
    n()
  )
tegu.data %>%
  summarise(
    MSVL = mean(Intake.SVL),
    SDSVL = sd(Intake.SVL)
  )
tegu.data %>%
  summarise(
    MMassL = mean(mass.g),
    SDMass = sd(mass.g)
  )
tegu.data %>%
  summarise(
    MFK = mean(fulton),
    SDFK = sd(fulton)
  )
tegu.data %>%
  summarise(
    MFat = mean(fat.g, na.rm = T),
    SDFat = sd(fat.g, na.rm = T)
  )
tegu.data %>%
  summarise(
    MFatPerc = mean(percfat, na.rm = T),
    SDFatPerc = sd(percfat, na.rm = T)
  )
tegu.data %>%
  subset(percfat >=0) %>%
  summarise(
    n()
  )

#Groups
tegu.data %>%
  group_by(sizeclass) %>%
  summarise(
    n()
  )
tegu.data %>%
  group_by(sizeclass, Analysis.Sex) %>%
  summarise(
    n()
  )
tegu.data %>%
  group_by(sizeclass) %>%
  summarise(
    MSVL = mean(Intake.SVL),
    SDSVL = sd(Intake.SVL)
  )
tegu.data %>%
  group_by(sizeclass) %>%
  summarise(
    MMassL = mean(mass.g),
    SDMass = sd(mass.g)
  )
tegu.data %>%
  group_by(sizeclass) %>%
  summarise(
    MFK = mean(fulton),
    SDFK = sd(fulton)
  )
tegu.data %>%
  group_by(sizeclass) %>%
  summarise(
    MFat = mean(fat.g, na.rm = T),
    SDFat = sd(fat.g, na.rm = T)
  )
tegu.data %>%
  group_by(sizeclass) %>%
  summarise(
    MFatPerc = mean(percfat, na.rm = T),
    SDFatPerc = sd(percfat, na.rm = T)
  )
tegu.data %>%
  subset(percfat >=0) %>%
  group_by(sizeclass) %>%
  summarise(
    n()
  )

#### 2. Calling and exploring native data----
Native <- read.csv("NativeTeguDat.csv")
merianae<-subset(Native, Native$Species %in% "merianae")
merianae$mass.g <- with(merianae, BM*1000)##body mass in grams
merianae$fulton <- with(merianae, (mass.g/SVL^3)*10^2)
merianae$percfat<-with(merianae, (FatBody/mass.g)*100)
merianae$lsvl<-log(merianae$SVL)
merianae$lmass<-log(merianae$mass.g)
merianae$Date.1 <- as.Date(merianae$Date, "%m/%d/%Y")

#add column for month and year
merianae<-merianae %>%
  dplyr::mutate(year = lubridate::year(merianae$Date.1), 
                month.numb = lubridate::month(merianae$Date.1), 
                day = lubridate::yday(merianae$Date.1))

#convert month.num to name
merianae$month<-month.abb[merianae$month.numb]
merianae$month<-factor(merianae$month, levels=month.abb)

#split into groups
merianae$sizeclass <- factor(ifelse(merianae$SVL <=20.2, "Group1", 
                                    ifelse(merianae$SVL>=30.0, "Group3","Group2")))

#remove outliers
#IQR for outliers in fulton
iqr<-IQR(merianae$fulton, na.rm=T)

lowerq=quantile(merianae$fulton, na.rm=T)[2]
upperq=quantile(merianae$fulton, na.rm=T)[4]

mild.threshold.upper = (iqr * 1.5) + upperq
mild.threshold.lower = lowerq - (iqr * 1.5)
mild.threshold.lower #1.931
mild.threshold.upper #4.4347

#remove outliers
merianae2<-merianae[which(merianae$fulton<4.434758 & merianae$fulton>1.931379),]
merianae2 <- merianae2[complete.cases(merianae2$Sex),]
merianae2 <- merianae2[complete.cases(merianae2$SVL),]
merianae2 <- merianae2[complete.cases(merianae2$mass.g),]

#All
merianae2 %>% 
  group_by(Sex) %>%
  summarise(
    n()
  )

merianae2 %>%
  summarise(
    MSVL = mean(SVL),
    SDSVL = sd(SVL)
  )
merianae2 %>%
  summarise(
    MMassL = mean(mass.g),
    SDMass = sd(mass.g)
  )
merianae2 %>%
  summarise(
    MFK = mean(fulton),
    SDFK = sd(fulton)
  )
merianae2 %>%
  summarise(
    MFat = mean(FatBody, na.rm = T),
    SDFat = sd(FatBody, na.rm = T)
  )
merianae2 %>%
  summarise(
    MFatPerc = mean(percfat, na.rm = T),
    SDFatPerc = sd(percfat, na.rm = T)
  )
merianae2 %>%
  subset(percfat >=0) %>%
  summarise(
    n()
  )

#Groups
merianae2 %>%
  group_by(sizeclass) %>%
  summarise(
    n()
  )
merianae2 %>%
  group_by(sizeclass, Sex) %>%
  summarise(
    n()
  )
merianae2 %>%
  group_by(sizeclass) %>%
  summarise(
    MSVL = mean(SVL),
    SDSVL = sd(SVL)
  )
merianae2 %>%
  group_by(sizeclass) %>%
  summarise(
    MMassL = mean(mass.g),
    SDMass = sd(mass.g)
  )
merianae2 %>%
  group_by(sizeclass) %>%
  summarise(
    MFK = mean(fulton),
    SDFK = sd(fulton)
  )
merianae2 %>%
  group_by(sizeclass) %>%
  summarise(
    MFat = mean(FatBody, na.rm = T),
    SDFat = sd(FatBody, na.rm = T)
  )
merianae2 %>%
  group_by(Sex) %>%
  summarise(
    MFatPerc = mean(percfat, na.rm = T),
    SDFatPerc = sd(percfat, na.rm = T)
  )
merianae2 %>%
  subset(percfat >=0) %>%
  group_by(sizeclass) %>%
  summarise(
    n()
  )

#### 3. Intrapopulation analysis----
  #### 3.1 South Florida----
    #### 3.1.1 Overall----
mean(tegu.data$percfat, na.rm = T); sd(tegu.data$percfat, na.rm = T)
mean(tegu.data$Intake.SVL, na.rm = T); sd(tegu.data$Intake.SVL, na.rm = T)
mean(tegu.data$mass.g, na.rm = T); sd(tegu.data$mass.g, na.rm = T)

    #### 3.1.2 By sex----
a <- subset(tegu.data, Analysis.Sex %in% "Female")
b <- subset(tegu.data, Analysis.Sex %in% "Male")
wilcox.test(a$Intake.SVL, b$Intake.SVL)
wilcox.test(a$mass.g, b$mass.g)
wilcox.test(a$percfat, b$percfat)

a %>%
  summarise(
    mean(percfat, na.rm = T),
    sd(percfat, na.rm = T)
  )
b %>%
  summarise(
    mean(percfat, na.rm = T),
    sd(percfat, na.rm = T)
  )

    #### 3.1.3 By size class----
#SVL
tegu.data %>%
  group_by(sizeclass) %>%
  do(w = wilcox.test(Intake.SVL ~ Analysis.Sex, data = ., paired = F)) %>%
  summarise(sizeclass, 
            Wilcox = w$p.value)

#Mass
tegu.data %>%
  group_by(sizeclass) %>%
  do(w = wilcox.test(mass.g ~ Analysis.Sex, data = ., paired = F)) %>%
  summarise(sizeclass, 
            Wilcox = w$p.value)

#fat percentage
tegu.data %>%
  group_by(sizeclass) %>%
  do(w = wilcox.test(percfat ~ Analysis.Sex, data = ., paired = F)) %>%
  summarise(sizeclass, 
            Wilcox = w$p.value)

    #### 3.1.4 By seasonal periods----
#Going into brumation
a <- subset(tegu.data,month %in% "Oct")
b <- subset(merianae2,month %in% "Mar")
wilcox.test(a$percfat, b$percfat)

#Coming out brumation
a <- subset(tegu.data,month %in% "Feb")
b <- subset(merianae2,month %in% "Sep")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Mar")
b <- subset(merianae2,month %in% "Oct")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Apr")
b <- subset(merianae2,month %in% "Nov")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "May")
b <- subset(merianae2,month %in% "Dec")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Jun")
b <- subset(merianae2,month %in% "Jan")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Jul")
b <- subset(merianae2,month %in% "Feb")
wilcox.test(a$percfat, b$percfat)

  #### 3.2 Argentina----

    #### 3.2.1 Overall----
wilcox.test(tegu.data$percfat, merianae2$percfat)
mean(tegu.data$percfat, na.rm = T); sd(tegu.data$percfat, na.rm = T)
mean(merianae2$percfat, na.rm = T); sd(merianae2$percfat, na.rm = T)

    #### 3.2.2 By sex----
a <- subset(merianae2, Sex %in% "female")
b <- subset(merianae2, Sex %in% "male")
wilcox.test(a$SVL, b$SVL)
a %>%
  summarise(
    mean(SVL),
    sd(SVL)
  )
b %>%
  summarise(
    mean(SVL),
    sd(SVL)
  )

wilcox.test(a$mass.g, b$mass.g)
a %>%
  summarise(
    mean(mass.g),
    sd(mass.g)
  )
b %>%
  summarise(
    mean(mass.g),
    sd(mass.g)
  )

wilcox.test(a$percfat, b$percfat)
a %>%
  summarise(
    mean(percfat, na.rm = T),
    sd(percfat, na.rm = T)
  )
b %>%
  summarise(
    mean(percfat, na.rm = T),
    sd(percfat, na.rm = T)
  )

    #### 3.2.3 By size class----
#SVL
merianae2 %>%
  subset(!sizeclass %in% "Group1") %>%
  group_by(sizeclass) %>%
  do(w = wilcox.test(SVL ~ Sex, data = ., paired = F)) %>%
  summarise(sizeclass, 
            Wilcox = w$p.value)

#Mass
merianae2 %>%
  subset(!sizeclass %in% "Group1") %>%
  group_by(sizeclass) %>%
  do(w = wilcox.test(mass.g ~ Sex, data = ., paired = F)) %>%
  summarise(sizeclass, 
            Wilcox = w$p.value)

#fat percentage
merianae2 %>%
  subset(!sizeclass %in% "Group1") %>%
  group_by(sizeclass) %>%
  do(w = wilcox.test(percfat ~ Sex, data = ., paired = F)) %>%
  summarise(sizeclass, 
            Wilcox = w$p.value)

    #### 3.2.4 By seasonal periods----
#Going into brumation
a <- subset(tegu.data,month %in% "Oct")
b <- subset(merianae2,month %in% "Mar")
wilcox.test(a$percfat, b$percfat)

#Coming out brumation
a <- subset(tegu.data,month %in% "Feb")
b <- subset(merianae2,month %in% "Sep")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Mar")
b <- subset(merianae2,month %in% "Oct")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Apr")
b <- subset(merianae2,month %in% "Nov")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "May")
b <- subset(merianae2,month %in% "Dec")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Jun")
b <- subset(merianae2,month %in% "Jan")
wilcox.test(a$percfat, b$percfat)

a <- subset(tegu.data,month %in% "Jul")
b <- subset(merianae2,month %in% "Feb")
wilcox.test(a$percfat, b$percfat)

#### 4. Interpopulation analysis (native vs non-native)----
  #### 4.1 Difference in traits----
    #### 4.1.1 Percent fat----
      #### 4.1.1.1 Overall----
#Just LA
tegu.data.LA <- subset(tegu.data, sizeclass %in% "Group3")
merianae2.LA <- subset(merianae2, sizeclass %in% "Group3")

wilcox.test(tegu.data.LA$percfat, merianae2.LA$percfat)
mean(tegu.data.LA$percfat, na.rm = T); sd(tegu.data.LA$percfat, na.rm = T)
mean(merianae2.LA$percfat, na.rm = T); sd(merianae2.LA$percfat, na.rm = T)

      #### 4.1.1.2 By sex----
#Just LA
a <- subset(tegu.data.LA, Analysis.Sex %in% "Female")
b <- subset(merianae2.LA,Sex %in% "female")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA, Analysis.Sex %in% "Male")
b <- subset(merianae2.LA,Sex %in% "male")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

      #### 4.1.1.4 By seasonal periods----
a <- subset(tegu.data.LA,month %in% "Feb")
b <- subset(merianae2.LA,month %in% "Sep")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Mar")
b <- subset(merianae2.LA,month %in% "Oct")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Apr")
b <- subset(merianae2.LA,month %in% "Nov")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA,month %in% "May")
b <- subset(merianae2.LA,month %in% "Dec")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Jun")
b <- subset(merianae2.LA,month %in% "Jan")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Jul")
b <- subset(merianae2.LA,month %in% "Feb")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Aug")
b <- subset(merianae2.LA,month %in% "Mar")
wilcox.test(a$percfat, b$percfat)

mean(a$percfat, na.rm = T); sd(a$percfat, na.rm = T)
mean(b$percfat, na.rm = T); sd(b$percfat, na.rm = T)

  #### 4.2 Difference in body condition-----  
    #### 4.2.1 Overall----
wilcox.test(tegu.data.LA$fulton, merianae2.LA$fulton)
mean(tegu.data.LA$fulton); sd(tegu.data.LA$fulton)
mean(merianae2.LA$fulton); sd(merianae2.LA$fulton)

    #### 4.2.2 By sex----
a <- subset(tegu.data.LA, Analysis.Sex %in% "Female")
b <- subset(merianae2.LA,Sex %in% "female")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

a <- subset(tegu.data.LA, Analysis.Sex %in% "Male")
b <- subset(merianae2.LA,Sex %in% "male")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

    #### 4.2.4 By seasonal period----
a <- subset(tegu.data.LA,month %in% "Feb")
b <- subset(merianae2.LA,month %in% "Sep")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Mar")
b <- subset(merianae2.LA,month %in% "Oct")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Apr")
b <- subset(merianae2.LA,month %in% "Nov")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

a <- subset(tegu.data.LA,month %in% "May")
b <- subset(merianae2.LA,month %in% "Dec")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Jun")
b <- subset(merianae2.LA,month %in% "Jan")
wilcox.test(a$fulton, b$fulton)

mean(a$fulton, na.rm = T); sd(a$fulton, na.rm = T)
mean(b$fulton, na.rm = T); sd(b$fulton, na.rm = T)

a <- subset(tegu.data.LA,month %in% "Jul")
b <- subset(merianae2.LA,month %in% "Feb")
wilcox.test(a$fulton, b$fulton)

#### 5. factors affecting body condition in South Florida----
  #### 5.1 variable selection----
data.model <- dplyr::select(tegu.data, c(fulton, year, julian, Rain.cm, Avg.Temp.C, Min.Temp.C,
                                         Max.Temp.C, HabCat, percfat, Analysis.Sex, sizeclass)) %>%
  mutate(HabCat = as.factor(HabCat)) %>%
  mutate(sizeclass = factor(sizeclass, levels = c("Group1", "Group2", "Group3"))) %>%
  mutate(year = factor(year, levels = c("2014", "2015", "2016", "2017", "2018")))
str(data.model)
summary(data.model)

set.seed(123)
Boruta_Analysis <- data.model %>%
  dplyr::select(-sizeclass) %>%
  drop_na() %>%
  Boruta(fulton ~ ., data = ., doTrace = 2, maxRuns = 1000)
plot(Boruta_Analysis)
attStats(Boruta_Analysis) %>%
  as.data.frame() %>%
  rownames_to_column('var') %>%
  dplyr::select(var, decision, meanImp) %>%
  arrange(desc(meanImp))

  #### 5.2 GAM----
set.seed(123)

m1 <- bam(fulton ~
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(percfat) +
            ti(julian, percfat) +
            ti(Rain.cm, percfat) +
            ti(Avg.Temp.C, percfat) +
            ti(Min.Temp.C, percfat) +
            ti(Max.Temp.C, percfat) +
            s(year, bs = 're') +
            s(sizeclass, bs = 're') +
            s(HabCat, bs = 're'),
          data = data.model, method = 'fREML', select = T, 
          nthreads = c(4,1), discrete = T)
summary(m1) #35.3%
k.check(m1) #Fine
appraise(m1, method = 'simulate') #Looks good

m2 <- bam(fulton ~ 
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(percfat) +
            s(julian, HabCat, bs = 'fs') +
            s(Rain.cm, HabCat, bs = 'fs') + 
            s(Avg.Temp.C, HabCat, bs = 'fs') +
            s(Min.Temp.C, HabCat, bs = 'fs') +
            s(Max.Temp.C, HabCat, bs = 'fs') +
            s(percfat, HabCat, bs = 'fs') +
            ti(julian, percfat) +
            ti(Rain.cm, percfat) +
            ti(Avg.Temp.C, percfat) +
            ti(Min.Temp.C, percfat) +
            ti(Max.Temp.C, percfat) +
            s(year, bs = 're') +
            s(sizeclass, bs = 're') ,
          data = data.model, method = 'fREML', select = T, 
          nthreads = c(30,1), discrete = T)
summary(m2) #36.3%
k.check(m2) #Fine
appraise(m2, method = 'simulate') #Looks good

m3 <- bam(fulton ~ 
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(percfat) +
            s(julian, year, bs = 'fs') +
            s(Rain.cm, year, bs = 'fs') + 
            s(Avg.Temp.C, year, bs = 'fs') +
            s(Min.Temp.C, year, bs = 'fs') +
            s(Max.Temp.C, year, bs = 'fs') +
            s(percfat, year, bs = 'fs') +
            ti(julian, percfat) +
            ti(Rain.cm, percfat) +
            ti(Avg.Temp.C, percfat) +
            ti(Min.Temp.C, percfat) +
            ti(Max.Temp.C, percfat) +
            s(HabCat, bs = 're') +
            s(sizeclass, bs = 're'),
          data = data.model, method = 'fREML', select = T, 
          nthreads = c(30,1), discrete = T)
summary(m3) #36.4%
k.check(m3) #Fine
appraise(m3, method = 'simulate') #Looks good

m4 <- bam(fulton ~ HabCat +
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(percfat) +
            s(julian, year, bs = 'fs') +
            s(Rain.cm, year, bs = 'fs') + 
            s(Avg.Temp.C, year, bs = 'fs') +
            s(Min.Temp.C, year, bs = 'fs') +
            s(Max.Temp.C, year, bs = 'fs') +
            s(percfat, year, bs = 'fs') +
            ti(julian, percfat) +
            ti(Rain.cm, percfat) +
            ti(Avg.Temp.C, percfat) +
            ti(Min.Temp.C, percfat) +
            ti(Max.Temp.C, percfat) +
            s(sizeclass, bs = 're'),
          data = data.model, method = 'fREML', select = T, 
          nthreads = c(30,1), discrete = T)
summary(m4) #37.3%
k.check(m4) #Fine
appraise(m4, method = 'simulate') #Looks good

m5 <- bam(fulton ~ HabCat +
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(percfat) +
            s(julian, year, bs = 'fs') +
            s(Rain.cm, year, bs = 'fs') + 
            s(Avg.Temp.C, year, bs = 'fs') +
            s(Min.Temp.C, year, bs = 'fs') +
            s(Max.Temp.C, year, bs = 'fs') +
            s(percfat, year, bs = 'fs') +
            ti(julian, percfat) +
            ti(Rain.cm, percfat) +
            ti(Avg.Temp.C, percfat) +
            ti(Min.Temp.C, percfat) +
            ti(Max.Temp.C, percfat) +
            s(sizeclass, bs = 're'),
          data = data.model, method = 'fREML', select = T, family = Gamma(link = "log"),
          nthreads = c(30,1), discrete = T)
summary(m5) #35.7%
k.check(m5) #Fine
appraise(m5, method = 'simulate') #Looks good

m1 <- bam(fulton ~
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(percfat) +
            ti(julian, percfat) +
            ti(Rain.cm, percfat) +
            ti(Avg.Temp.C, percfat) +
            ti(Min.Temp.C, percfat) +
            ti(Max.Temp.C, percfat) +
            s(year, bs = 're') +
            s(sizeclass, bs = 're') +
            s(HabCat, bs = 're'),
          data = data.model, method = 'fREML', select = T, 
          nthreads = c(30,1), discrete = T)
summary(m1) #35.3%
k.check(m1) #Fine
appraise(m1, method = 'simulate') #Looks good

m6 <- bam(fulton ~
            s(julian) +
            s(Rain.cm) + 
            s(Avg.Temp.C) +
            s(Min.Temp.C) +
            s(Max.Temp.C) +
            s(year, bs = 're') +
            s(sizeclass, bs = 're') +
            s(HabCat, bs = 're'),
          data = data.model, method = 'fREML', select = T, 
          nthreads = c(30,1), discrete = T)
summary(m6) #17.6%
k.check(m6) #Fine
appraise(m6, method = 'simulate') #Looks good


#Model selection
AIC(m1, m2, m3, m4, m5, m6) #m1 and m4 best
anova(m1, m4, test = 'F') #No differences between m1 and m4, choose any.

#Graph m4
#Plotting parametric predictors
termplot(m4) 

#graph marginal effects
a <- plot_predictions(m4, condition = "julian", type = 'response', rug = T) + 
  labs(y = "Expected response", x = "Julian day") +
  theme_bw()

b <- plot_predictions(m4, condition = "Min.Temp.C", type = 'response', rug = T) + 
  labs(y = "Expected response", x = "Minimum Temperature (\u00b0C)") +
  theme_bw()

c <- plot_predictions(m4, condition = "percfat", type = 'response', rug = T) + 
  labs(y = "Expected response", x = "Percent fat") +
  theme_bw()

#Plot best predictor by parametric variable
d <- plot_predictions(m4, condition = c("percfat", 'HabCat'), type = 'response', rug = T) +
  labs(y = "Expected response", x = "Percent fat", color = "Habitat Categories", fill = "Habitat Categories") +
  theme_bw()

#Plot bivariate effects
e <- draw(m4, select = c("ti(Rain.cm,percfat)"), scale = 'free') +
  labs(title = "") +
  theme_bw()

#graph smooth factor effects
f <- draw(m4, select = c("s(Rain.cm,year)",
                    "s(Avg.Temp.C,year)",
                    "s(Max.Temp.C,year)",
                    "s(percfat,year)"), scale = 'free') +
  plot_layout(guides = "collect") &
  labs(title = "") &
  theme_bw()

#### Figure 2----
merianae2.LA <- merianae2.LA %>%
  mutate(month_Sta = case_when(month == "Sep" ~ 1,
                               month == "Oct" ~ 2,
                               month == "Nov" ~ 3,
                               month == "Dec" ~ 4,
                               month == "Jan" ~ 5,
                               month == "Feb" ~ 6,
                               month == "Mar" ~ 7,
                               month == "Apr" ~ 8,
                               month == "May" ~ 9,
                               month == "Jun" ~ 10,
                               month == "Jul" ~ 11,
                               month == "Aug" ~ 12),
         dataset = "Argentina") %>%
  filter(!is.na(month_Sta & percfat))

tegu.data.LA <- tegu.data.LA %>%
  mutate(month_Sta = case_when(month == "Feb" ~ 1,
                               month == "Mar" ~ 2,
                               month == "Apr" ~ 3,
                               month == "May" ~ 4,
                               month == "Jun" ~ 5,
                               month == "Jul" ~ 6,
                               month == "Aug" ~ 7,
                               month == "Sep" ~ 8,
                               month == "Oct" ~ 9,
                               month == "Nov" ~ 10,
                               month == "Dic" ~ 11,
                               month == "Jan" ~ 12),
         dataset = "Florida") %>%
  filter(!is.na(month_Sta & percfat))

merianae2.LA_gr <- dplyr::select(merianae2.LA, c(percfat, fulton, month_Sta, SVL))
tegu.data.LA_gr <- tegu.data.LA %>%
  dplyr::select(percfat, fulton, month_Sta, Intake.SVL) %>%
  rename(SVL = Intake.SVL)

merianae2.LA_gr$Source <- "Cordoba"
tegu.data.LA_gr$Source <- "Florida"

a <- rbind(merianae2.LA_gr, tegu.data.LA_gr)

fat_gr <- ggplot(a, aes(y = percfat, x = as.factor(month_Sta), color = Source)) +
  geom_boxplot() +
  ylim(0, 10) +
  labs(x = "", y = "Percentage fat(%)") +
  theme_bw()

fulton_gr <- ggplot(a, aes(y = fulton, x = as.factor(month_Sta), color = Source)) +
  geom_boxplot() +
  ylim(2, 4.5) +
  labs(x = "", y = "Fulton's K") +
  theme_bw()

df_summary <- a %>%
  # Create a grouping variable 'distance_bin' every 10 cm
  mutate(distance_bin = cut(SVL, breaks = seq(30, 50, by = 2), right = FALSE))

sam_size <- ggplot(df_summary, aes(y = percfat, x = distance_bin, color = Source)) +
  geom_boxplot() +
  labs(x = "Snout-vent length (cm)", y = "Percentage fat (%)") +
  theme_bw()

(fat_gr + fulton_gr) / sam_size + plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave("./Figures/Figure2.jpeg", plot = last_plot(), height = 1500, width = 2000, dpi = 300, units = 'px')


#### Figure 3----
(a + b + c) / (d + e) / f

ggsave("./Figures/Figure3.jpeg", plot = last_plot(), height = 3000, width = 2500, dpi = 270,
       units = 'px')
