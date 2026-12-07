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
library(ggeffects)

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
#View(Bsize.sub)

Bsize_means <- Bsize %>%
  group_by(Urban, Treatment) %>%
  summarise(
    mean_size = mean(size, na.rm = TRUE),
    se_size   = sd(size, na.rm = TRUE) / sqrt(sum(!is.na(size)))
  )
#print(Bsize_means)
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


anova(subblast) #diff in treatment and populations!

#subsetbois<-
ggplot(Bsize.sub.summary, aes(x=Urban, y=mean.size, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'A. Blastula', x = 'subset', y = 'Blastula Size (mm)')+
  scale_fill_manual(values=treat.colors)

meanblast<-lmer(mean.size~Treatment*Urban+ (1|Experiment), data=Bsize.sub.summary) 
anova(meanblast)

###stats####
subblast<-lmer(size~Treatment*Urban+ (1|Experiment)+(1|BeakerID), data=Bsize.sub) 
aov.blast<-anova(subblast)
aov.blast$p.adj <- p.adjust(aov.blast$`Pr(>F)`, method = "BH")
aov.blast


#ggsave("subblast_size.png",subsetbois, width=20, height=15, units = "cm")

# Using ggpredict (predictions at the margin/mean)
Bsize.sub.predict <- ggpredict(subblast, terms = c("Treatment", "Urban"))
names(Bsize.sub.predict)[names(Bsize.sub.predict) == "x"] <- "Treatment"
names(Bsize.sub.predict)[names(Bsize.sub.predict) == "group"] <- "Urban"


#just effect sizes
ggplot(Bsize.sub.predict, aes(x = Urban, y = predicted, color = Treatment)) +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high),
                  position = position_dodge(width = 0.4)) +
  theme_box() +
  labs(title = "A. Blastula", x = "",
       y = "Predicted Blastula Size ") +
  scale_color_manual(values = treat.colors)

####accounting for experiment by plotting the residuals####
subblast.exp<-lmer(size~(1|Experiment), data=Bsize.sub) 
subblast.exprez<-resid(subblast.exp)
Bsize.sub.residuals<-cbind(Bsize.sub, subblast.exprez)

Bsize.sub.residuals<- Bsize.sub.residuals %>%
  rename("exp.resid" = "...8")

Bsize.sub.residuals$Treatment <- as.factor(Bsize.sub.residuals$Treatment)
Bsize.sub.residuals$Urban<- as.factor(Bsize.sub.residuals$Urban)
#account for experiment & beaker as a random variable

subblast.res<-lm(exp.resid~Treatment*Urban, data=Bsize.sub.residuals) 
anova(subblast.res) #diff in treatment and populations!
summary(subblast.res)

# Using ggpredict (predictions at the margin/mean)
Bsize.sub.res.predict <- ggpredict(subblast.res, terms = c("Treatment", "Urban"))
names(Bsize.sub.res.predict)[names(Bsize.sub.res.predict) == "x"] <- "Treatment"
names(Bsize.sub.res.predict)[names(Bsize.sub.res.predict) == "group"] <- "Urban"

fig4A<-ggplot(Bsize.sub.residuals, aes(x=Urban, y=exp.resid, fill=Treatment)) +
  geom_violin()+ theme_box()+
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "pointrange",
               position = position_dodge(width = 0.9), show.legend = FALSE,
               color = "black", size = 0.5, linewidth = 1) +
  labs(title = 'A. Blastula', x = '', y = 'Blastula Size (exp-controlled)')+
  scale_fill_manual(values=treat.colors)
ggsave("blastsize_exp.png",fig4A, width=20, height=15, units = "cm")

#just effect sizes
ggplot(Bsize.sub.res.predict, aes(x = Urban, y = predicted, color = Treatment)) +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high),
                  position = position_dodge(width = 0.4)) +
  theme_box() +
  labs(title = "A. Blastula", x = "",
       y = "Predicted Blastula Size Residuals (exp-controlled)") +
  scale_color_manual(values = treat.colors)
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
ggplot(Gsize.sub1, aes(x=Urban, y=Height_mm, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'B. Gastrula', x = '', y = 'Gastrula Height (mm)')+
  scale_fill_manual(values=treat.colors)

subgastH<-lmer(Height_mm~Treatment*Urban+ (1|Experiment)+(1|BeakerID), data=Gsize.sub1) 
anova(subgastH)

#stomachplot<-
ggplot(Gsize.sub1, aes(x=Urban, y=Stomach_Length_mm, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'A. Gastrula', x = '', y = 'Gastrula Stomach Length (mm)')+
  scale_fill_manual(values=treat.colors)

###stats####
gastH<-lmer(Height_mm~Treatment*Urban+ (1|Experiment)+(1|BeakerID), data=Gsize.sub1) 
aov.gastH<-anova(gastH)
aov.gastH$p.adj <- p.adjust(aov.gastH$`Pr(>F)`, method = "BH")
aov.gastH

gastSL<-lmer(Stomach_Length_mm~Treatment*Urban+ (1|Experiment)+(1|BeakerID), data=Gsize.sub1) 
aov.gastSL<-anova(gastSL)
aov.gastSL$p.adj <- p.adjust(aov.gastSL$`Pr(>F)`, method = "BH")
aov.gastSL
#save plots as pictures
#ggsave("gast_size.png",heightplot, width=20, height=15, units = "cm")
#ggsave("gast_stomach.png",stomachplot, width=20, height=15, units = "cm") 

####accounting for experiment by plotting the residuals####
subgastH.exp<-lmer(Height_mm~(1|Experiment), data=Gsize.sub1) 
subgastH.exprez<-resid(subgastH.exp)
Gsize.sub.residuals<-cbind(Gsize.sub1, subgastH.exprez)

Gsize.sub.residuals<- Gsize.sub.residuals %>%
  rename("exp.resid" = "...11")

Gsize.sub.residuals$Treatment <- as.factor(Gsize.sub.residuals$Treatment)
Gsize.sub.residuals$Urban<- as.factor(Gsize.sub.residuals$Urban)
#account for experiment & beaker as a random variable

subgastH.res<-lm(exp.resid~Treatment*Urban, data=Gsize.sub.residuals) 
anova(subgastH.res) #diff in treatment and populations!
summary(subgastH.res)

fig4B<-ggplot(Gsize.sub.residuals, aes(x=Urban, y=exp.resid, fill=Treatment)) +
  geom_violin()+ theme_box()+
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "pointrange",
               position = position_dodge(width = 0.9), show.legend = FALSE,
               color = "black", size = 0.5, linewidth = 1) +
  labs(title = 'B. Gastrula', x = '', y = 'Gastrula Height (exp-controlled)')+
  scale_fill_manual(values=treat.colors)

ggsave("gastheight_exp.png",fig4B, width=20, height=15, units = "cm")

#SL
subgastSL.exp<-lmer(Stomach_Length_mm~(1|Experiment), data=Gsize.sub1) 
subgastSL.exprez<-resid(subgastSL.exp)
GSL.sub.residuals<-cbind(Gsize.sub1, subgastSL.exprez)

GSL.sub.residuals<- GSL.sub.residuals %>%
  rename("exp.resid" = "...11")

GSL.sub.residuals$Treatment <- as.factor(GSL.sub.residuals$Treatment)
GSL.sub.residuals$Urban<- as.factor(GSL.sub.residuals$Urban)
#account for experiment & beaker as a random variable

subgastSL.res<-lm(exp.resid~Treatment*Urban, data=GSL.sub.residuals) 
anova(subgastSL.res) #diff in treatment and populations!
summary(subgastSL.res)

suppgast<-ggplot(GSL.sub.residuals, aes(x=Urban, y=exp.resid, fill=Treatment)) +
  geom_violin()+ theme_box()+   
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "pointrange",
               position = position_dodge(width = 0.9), show.legend = FALSE,
               color = "black", size = 0.5, linewidth = 1) +
  labs(title = 'A. Gastrula', x = '', y = 'Gastrula Stomach Length (exp-controlled)')+
  scale_fill_manual(values=treat.colors)

ggsave("gastSL_exp.png",suppgast, width=20, height=15, units = "cm")
 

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



# Using ggpredict (predictions at the margin/mean)
#size
Gsize.sub.res.predict <- ggpredict(subgastH.res, terms = c("Treatment", "Urban"))
names(Gsize.sub.res.predict)[names(Gsize.sub.res.predict) == "x"] <- "Treatment"
names(Gsize.sub.res.predict)[names(Gsize.sub.res.predict) == "group"] <- "Urban"
#SL
subgastSL.res.predict <- ggpredict(subgastSL.res, terms = c("Treatment", "Urban"))
names(subgastSL.res.predict)[names(subgastSL.res.predict) == "x"] <- "Treatment"
names(subgastSL.res.predict)[names(subgastSL.res.predict) == "group"] <- "Urban"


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

#Box plots-Body Length
#sizeplut<-
ggplot(Psize, aes(x=Urban, y=BL_mm, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'C. Pluteus', x = '', y = 'Pluteus Body Length (mm)')+
  scale_fill_manual(values = c("NP" = "#C77DFF", "C" = "#C8E9A0"))
#ggsave("plut_sizeurban.png",sizeplut, width=20, height=15, units = "cm")

###stats####
subplutBL<-lmer(BL_mm~Treatment*Urban+ (1|Experiment)+(1|BeakerID), data=Psize) 
aov.plutBL<-anova(subplutBL)
aov.plutBL$p.adj <- p.adjust(aov.plutBL$`Pr(>F)`, method = "BH")
aov.plutBL

subplutAL<-lmer(avg_AL~Treatment*Urban+ (1|Experiment)+(1|BeakerID), data=Psize) 
aov.plutAL<-anova(subplutAL)
aov.plutAL$p.adj <- p.adjust(aov.plutAL$`Pr(>F)`, method = "BH")
aov.plutAL

####accounting for experiment by plotting the residuals####
modelPBL<-lmer(BL_mm~Treatment*Urban+ (1|Experiment), data=Psize) 
anova(modelPBL) #diff in treatment and populations!

PBL.exp<-lmer(BL_mm~(1|Experiment), data=Psize) 
PBL.exprez<-resid(PBL.exp)
PBL.residuals<-cbind(Psize, PBL.exprez)

PBL.residuals<- PBL.residuals %>%
  rename("exp.resid" = "PBL.exprez")

PBL.residuals$Treatment <- as.factor(PBL.residuals$Treatment)
PBL.residuals$Urban<- as.factor(PBL.residuals$Urban)
#account for experiment & beaker as a random variable

PBL.res<-lm(exp.resid~Treatment*Urban, data=PBL.residuals) 
anova(PBL.res) #diff in treatment and populations!
summary(PBL.res)


fig4C<-ggplot(PBL.res, aes(x=Urban, y=exp.resid, fill=Treatment)) +
  geom_violin()+ theme_box()+
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "pointrange",
               position = position_dodge(width = 0.9), show.legend = FALSE,
               color = "black", size = 0.5, linewidth = 1) +
  labs(title = 'C. Pluteus', x = '', y = 'Pluteus Body Length (exp-controlled)')+
  scale_fill_manual(values=treat.colors)

ggsave("plutsize_exp.png",fig4C, width=20, height=15, units = "cm")

#AL
PAL.exp<-lmer(avg_AL~(1|Experiment), data=Psize,  na.action = na.exclude)) 
PAL.exprez<-resid(PAL.exp)
PAL.residuals<-cbind(Psize, PAL.exprez)

PAL.residuals<- PAL.residuals %>%
  rename("exp.resid" = "PAL.exprez")

PBL.residuals$Treatment <- as.factor(PBL.residuals$Treatment)
PBL.residuals$Urban<- as.factor(PBL.residuals$Urban)
#account for experiment & beaker as a random variable

PBL.res<-lm(exp.resid~Treatment*Urban, data=PBL.residuals) 
anova(PAL.res) #diff in treatment and populations!
summary(PAL.res)


suppplut<-ggplot(PAL.res, aes(x=Urban, y=exp.resid, fill=Treatment)) +
  geom_violin()+ theme_box()+
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "pointrange",
               position = position_dodge(width = 0.9), show.legend = FALSE,
               color = "black", size = 0.5, linewidth = 1) +
  labs(title = 'B.Pluteus', x = '', y = 'Pluteus Arm Length (exp-controlled)')+
  scale_fill_manual(values=treat.colors)
ggsave("plutAL_exp.png",suppplut, width=20, height=15, units = "cm")

# Using ggpredict (predictions at the margin/mean)
#BL
subplutBL.res.predict <- ggpredict(PBL.res, terms = c("Treatment", "Urban"))
names(subplutBL.res.predict)[names(subplutBL.res.predict) == "x"] <- "Treatment"
names(subplutBL.res.predict)[names(subplutBL.res.predict) == "group"] <- "Urban"
#AL
subplutAL.res.predict <- ggpredict(PAL.res, terms = c("Treatment", "Urban"))
names(subplutAL.res.predict)[names(subplutAL.res.predict) == "x"] <- "Treatment"
names(subplutAL.res.predict)[names(subplutAL.res.predict) == "group"] <- "Urban"

#just effect sizes
ggplot(PAL_predict, aes(x = Urban, y = predicted, color = Treatment)) +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high),
                  position = position_dodge(width = 0.4)) +
  theme_box() +
  labs(title = "C. Pluteus", x = "",
       y = "Predicted Body Length ") +
  scale_color_manual(values = treat.colors)

summary(Psize$PhotoID)
#average arm lengths
Psize <- Psize %>% 
  mutate(avg_AL=((AL1_mm + AL2_mm)/2))

#Box plots-Arm Length
#armplut<-
ggplot(Psize, aes(x=Urban, y=avg_AL, fill=Treatment)) +
  geom_boxplot()+ theme_box()+
  labs(title = 'C. Pluteus', x = '', y = 'Pluteus Arm Length (mm)')+
  scale_fill_manual(values = c("NP" = "#C77DFF", "C" = "#C8E9A0"))
ggsave("plut_armlenghturban.png",armplut, width=20, height=15, units = "cm")


##testing variance in data!! #none
leveneTest(mean.AL ~ Treatment*Urban, data = Psize.summary.AL)

Psize_mean<- Psize %>%
  group_by(Urban, Treatment, Experiment) %>%
  summarise(mean.size = mean(BL_mm, na.rm = TRUE),
            se_size   = sd(BL_mm, na.rm = TRUE) / sqrt(sum(!is.na(BL_mm)))
  )

meanPBL<-lmer(mean.size~Treatment*Urban+ (1|Experiment), data=Psize_mean) 
anova(meanPBL)

print(Psize_mean)
#Urban    Treatment mean.size se_size
#<chr>    <chr>         <dbl>   <dbl>
#1 Nonurban C             0.219 0.00193
#2 Nonurban NP            0.224 0.00275
#3 Urban    C             0.225 0.00189
#4 Urban    NP            0.241 0.00152