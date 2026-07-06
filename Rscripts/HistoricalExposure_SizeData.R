##HISTORICALEXPOSURE STUDY SCRIPT CH2###
##SIZE DATA###

setwd("~/Desktop/purp development/2024_WBML")

library(ggplot2)
library(tidyr)
library(dplyr)
library(tidyverse)
library(car)
library(lme4)
library(emmeans)
library(RColorBrewer)

#figure theme to keep things consistent
theme_box <- function(base_size = 11, base_family = '') {
  theme_classic() %+replace% 
    theme(text = element_text(size = 20)) 
}

###BLASTULA####
#Import the blastula measurements, select and rename useful columns, and
#add a column for experiments 1 and 2
Bsize<-read.csv("2024_WBML/HE_Blastula_measurements.csv") 
#view(Bsize)
Bsize<- Bsize %>% 
  group_by(BeakerID, Population, MatePair, Treatment, Experiment, Urban) %>% 
  rename (size=Horizontal.mm.)

Bsize<- Bsize %>% 
  mutate(
    Urban = case_when(
      Population %in% c("Wh", "Cab") ~ "urban",     # replace with your actual "urban" populations
      Population %in% c("Trp", "Twp") ~ "nonurban"))


Bsize<-Bsize %>% select_if(~ !all(is.na(.))) #remove NA columns
Bsize<-Bsize %>% na.omit() ##remove NA rows

#Organize Populations with better labels
Bsize$Population<- factor(x=Bsize$Population, labels=c(
  "Cab" ="Urban, Cabrillo Beach",
  "Trp" = "Nonurban, Treasure Park",
  "Twp" = "Nonurban, Twin Pts",
  "Wh" = "Urban, White Pt"
))

#Reorder so urban sites are first and nonurban are second
Bsize$Population=factor(Bsize$Population,levels=c("Urban, Cabrillo Beach", "Urban, White Pt", "Nonurban, Treasure Park", "Nonurban, Twin Pts"))


#Box plots
bigbois<-
ggplot(Bsize, aes(x=Population, y=size, fill=Treatment)) +
    geom_boxplot()+ theme_classic()+
    labs(title = 'A. Blastula', x = 'Population', y = 'Blastula Size (nm)')+
    scale_fill_brewer(palette = "PRGn")
  
#ggsave("blast_size.png",bigbois, width=32, height=15, units = "cm") 

#subset out giant Cabrillo Blastula
Bsize.sub<- Bsize %>% 
  group_by(BeakerID, Population, MatePair, Treatment, size, Experiment, Urban) %>% 
  filter(size <= 0.13) %>% 
  select(size)
View(Bsize.sub)

Bsize_means <- Bsize %>%
  group_by(Urban, Treatment) %>%
  summarise(
    mean_size = mean(size, na.rm = TRUE),
    se_size   = sd(size, na.rm = TRUE) / sqrt(sum(!is.na(size)))
  )
print(Bsize_means)
#  Urban    Treatment mean_size   se_size
#<chr>    <chr>         <dbl>     <dbl>
#1 nonurban C            0.0881 0.0000941
#2 nonurban NP           0.0863 0.000745 
#3 urban    C            0.0951 0.000998 
#4 urban    NP           0.0858 0.000350 


Bsize.sub.summary<- Bsize.sub %>% 
  group_by(BeakerID,Population, MatePair, Treatment, Experiment, Urban) %>% 
  summarize(mean.size=mean(size), se.prop=(sd(size)/sqrt(length(size))))

treat.colors<-(c("NP" = "#C77DFF", "C" = "#C8E9A0"))
#subsetbois<-
ggplot(Bsize.sub.summary, aes(x=Urban, y=mean.size, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  #facet_wrap("Experiment")+
  labs(title = 'A. Blastula', x = 'subset', y = 'Blastula Size (mm)')+
  scale_fill_manual(values=treat.colors)

ggsave("subblast_size.png",subsetbois, width=20, height=15, units = "cm")

#account for experiment & beaker as a random variable
subblast<-lmer(mean.size~Treatment*Urban+ (1|Experiment), data=Bsize.sub.summary) 
anova(subblast) #diff in treatment and populations!
summary(subblast)

####accounting for experiment by plotting the residuals####
subblast.exp<-lmer(size~(1|Experiment), data=Bsize.sub) 
subblast.exprez<-resid(subblast.exp)
Bsize.sub.residuals<-cbind(Bsize.sub, subblast.exprez)

Bsize.sub.residuals<- Bsize.sub.residuals %>%
  rename("exp.resid" = "...8")

ggplot(Bsize.sub.residuals, aes(x=Urban, y=exp.resid, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  #facet_wrap("Experiment")+
  labs(title = 'A. Blastula', x = 'subset.residuals', y = 'Blastula Size (mm)')+
  scale_fill_manual(values=treat.colors)

#account for experiment & beaker as a random variable
subblast.res<-lmer(size~Treatment*Urban, data=Bsize.sub.residuals) 
anova(subblast.res) #diff in treatment and populations!
summary(subblast.res)
####

###GASTRULA####
##measurement ####
#figure theme to keep things consistent
#new theme for size
theme_box <- function(base_size = 11, base_family = '') {
  theme_box() %+replace% 
    theme(text = element_text(size = 20)) 
}
####Populations#####
#Import the measurements, select and rename useful columns, and
#add a column for experiments 1 and 2
Gsize<-read.csv("2024_WBML/HE_Gastrula_measurements.csv") 

Gsize<-Gsize %>% select_if(~ !all(is.na(.))) #remove NA columns
Gsize<-Gsize %>% na.omit() ##remove NA rows

#Organize Populations with better labels
Gsize$Population<- factor(x=Gsize$Population, labels=c(
  "Cab" ="Urban, Cabrillo Beach",
  "Trp" = "Nonurban, Treasure Park",
  "Twp" = "Nonurban, Twin Pts",
  "Wh" = "Urban, White Pt"
))

#Reorder so urban sites are first and nonurban are second
Gsize$Population=factor(Gsize$Population,levels=c("Urban, Cabrillo Beach", "Urban, White Pt", "Nonurban, Treasure Park", "Nonurban, Twin Pts"))

#Box plots-Height
ggplot(Gsize, aes(x=Population, y=Height_mm, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'Gastrula Height (mm)', x = 'Population', y = 'Gastrula Height (mm)')

#subsetting big boys
Gsize.sub1<- Gsize %>% 
  group_by(Stage, BeakerID, Population, MatePair, Treatment, Urban, Height_mm, Stomach_Length_mm, Experiment, Beaker) %>%
  filter(Height_mm <= 0.75) %>% 
  select(Height_mm)

#gastrula height avgs
Gsize.sub.summary.h<- Gsize.sub1 %>% 
  group_by(BeakerID,Population, MatePair, Treatment, Experiment, Urban) %>% 
  summarize(mean.height=mean(Height_mm))

#gastrula stomach avgs
Gsize.sub.summary.sl<- Gsize.sub1 %>% 
  group_by(BeakerID,Population, MatePair, Treatment, Experiment, Urban)%>% 
  summarize(mean.stomach= mean(Stomach_Length_mm))

#heightplot<-
ggplot(Gsize.sub.summary.h, aes(x=Urban, y=mean.height, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'B. Gastrula', x = '', y = 'Gastrula Height (mm)')+
  scale_fill_manual(values=treat.colors)

#stomachplot<-
ggplot(Gsize.sub.summary.sl, aes(x=Urban, y=mean.stomach, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'A. Gastrula', x = '', y = 'Gastrula Stomach Length (mm)')+
  scale_fill_manual(values=treat.colors)

#save plots as pictures
ggsave("gast_size.png",heightplot, width=20, height=15, units = "cm")
ggsave("gast_stomach.png",stomachplot, width=20, height=15, units = "cm") 

#test for size variation with treatment, blocking by population
Gh<-lmer(mean.height~Treatment*Urban + (1|Experiment), data=Gsize.sub.summary.h) 
anova(Gh) 

Gs<-lmer(mean.stomach~Treatment*Urban+ (1|Experiment), data=Gsize.sub.summary.sl)
anova(Gs)

Gsize_means <- Gsize.sub1 %>%
  group_by(Urban, Treatment) %>%
  summarise(
    mean.SL = mean(Stomach_Length_mm, na.rm=TRUE),
    se_size   = sd(Stomach_Length_mm, na.rm = TRUE) / sqrt(sum(!is.na(Stomach_Length_mm)))
)
print(Gsize_means)

#  Urban    Treatment mean_size   se_size
#<chr>    <chr>         <dbl>     <dbl>
#1 Nonurban C          0.0846 0.000607
#2 Nonurban NP         0.0870 0.000835
#3 Urban    C          0.0861 0.000576
#4 Urban    NP         0.0913 0.000615 

##subset out white point to see if pattern still holds
Gsize.subW<- Gsize.sub1 %>% 
  group_by(Stage, BeakerID, Population, MatePair, Treatment, Urban, Height_mm, Stomach_Length_mm, Experiment, Beaker) %>%
  subset(Population!="Urban, White Pt")

#heightplot<-
ggplot(Gsize.subW, aes(x=Urban, y=Height_mm, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'Gastrula Height (mm)', x = 'Population', y = 'Gastrula Height (mm)')+
  scale_fill_manual(values=treat.colors)

#stomachplot<-
ggplot(Gsize.subW, aes(x=Urban, y=Stomach_Length_mm, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'Gastrula SL w/o Wh', x = 'Population', y = 'Gastrula Stomach Length (mm)')+
  scale_fill_manual(values=treat.colors)

GhW<-lmer(Height_mm~Treatment*Urban + (1|Experiment), data=Gsize.subW) 
anova(GhW) 

GsW<-lmer(Stomach_Length_mm~Treatment*Urban+ (1|Experiment), data=Gsize.subW)
anova(GsW)


Gsize_meansW <- Gsize.subW %>%
  group_by(Treatment) %>%
  summarise(mean.size = mean(Stomach_Length_mm, na.rm = TRUE))
print(Gsize_meansW)
######

###PLUTEUS####
Psize<-read.csv("2024_WBML/HE_Pluteus7dpf_measurements.csv")
#View(Psize)

#Psize<-Psize %>% select_if(~ !all(is.na(.))) #remove NA columns

#Organize Populations with better labels
Psize$Population<- factor(x=Psize$Population, labels=c(
  "Cab" ="Urban, Cabrillo Beach",
  "Trp" = "Nonurban, Treasure Park",
  "Twp" = "Nonurban, Twin Pts",
  "Wh" = "Urban, White Pt"
))

#Reorder so urban sites are first and nonurban are second
Psize$Population=factor(Psize$Population,levels=c("Urban, Cabrillo Beach", "Urban, White Pt", "Nonurban, Treasure Park", "Nonurban, Twin Pts"))

#plut BL avgs
Psize.summary.BL<- Psize %>% 
  group_by(BeakerID,Population, MatePair, Treatment, Experiment, Urban) %>% 
  summarize(mean.BL=mean(BL_mm))

#Box plots-Body Length
#sizeplut<-
ggplot(Psize.summary.BL, aes(x=Urban, y=mean.BL, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'C. Pluteus', x = '', y = 'Pluteus Body Length (mm)')+
  scale_fill_manual(values = c("NP" = "#C77DFF", "C" = "#C8E9A0"))

ggsave("plut_sizeurban.png",sizeplut, width=20, height=15, units = "cm")

#average arm lengths
Psize <- Psize %>% 
  mutate(avg_AL=((AL1_mm + AL2_mm)/2))

#plut AL avgs (for beaker)
Psize.summary.AL<- Psize %>% 
  group_by(BeakerID,Population, MatePair, Treatment, Experiment, Urban) %>% 
  summarize(mean.AL=mean(avg_AL))

#Box plots-Arm Length
#armplut<-
ggplot(Psize.summary.AL, aes(x=Urban, y=mean.AL, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'C. Pluteus', x = '', y = 'Pluteus Arm Length (mm)')+
  scale_fill_manual(values = c("NP" = "#C77DFF", "C" = "#C8E9A0"))
ggsave("plut_armlenghturban.png",armplut, width=20, height=15, units = "cm")

pbl_u<-lmer(mean.BL~Treatment*Urban + (1|Experiment) , data=Psize.summary.BL) 
anova(pbl_u)

pal_u<-lmer(mean.AL~Treatment*Urban+ (1|Experiment), data=Psize.summary.AL) 
anova(pal_u)

##testing variance in data!! #none
leveneTest(mean.AL ~ Treatment*Urban, data = Psize.summary.AL)

Psize_mean<- Psize %>%
  group_by(Urban, Treatment) %>%
  summarise(mean.size = mean(BL_mm, na.rm = TRUE),
            se_size   = sd(BL_mm, na.rm = TRUE) / sqrt(sum(!is.na(BL_mm)))
  )
print(Psize_mean)
#Urban    Treatment mean.size se_size
#<chr>    <chr>         <dbl>   <dbl>
#1 Nonurban C             0.219 0.00193
#2 Nonurban NP            0.224 0.00275
#3 Urban    C             0.225 0.00189
#4 Urban    NP            0.241 0.00152