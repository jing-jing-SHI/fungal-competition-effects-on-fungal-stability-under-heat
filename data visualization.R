# set up work directory
getwd()
setwd()

# load packages
library(tidyverse)
library(ggpubr)

# read files 

data1 <- read.csv("Biomass_mono.csv", header = T)
data2 <- read.csv("mono_20_average growth rate.csv", header = T)
data3 <- read.csv("Biomass_mono&pairs.csv", header = T)

Me_1 <- read.csv("M. elata_radial growth.csv", header = T)
Ms_1 <- read.csv("M. sextelata_radial growth.csv", header = T)
Ta_1 <- read.csv("T. atroviride_radial growth.csv", header = T)
Tr_1 <- read.csv("T. rossicum_radial growth.csv", header = T)

Biomass_mono20 <- subset(data1, Temperature=="control")

# set the order of factor levels
Me_1$Temperature <- factor(Me_1$Temperature)
Me_1$Taxa.Interaction <- factor(Me_1$Taxa.Interaction, 
                                levels = c("monoculture", "with M. sextelata", "with T. atroviride", "with T. rossicum"))
Me_1$Nutrient <- factor(Me_1$Nutrient, levels = c("low", "high"))

Ms_1$Temperature <- factor(Ms_1$Temperature)
Ms_1$Taxa.Interaction <- factor(Ms_1$Taxa.Interaction, 
                                levels = c("monoculture", "with M. elata", "with T. atroviride", "with T. rossicum"))
Ms_1$Nutrient <- factor(Ms_1$Nutrient, levels = c("low", "high"))

Ta_1$Temperature <- factor(Ta_1$Temperature)
Ta_1$Taxa.Interaction <- factor(Ta_1$Taxa.Interaction, 
                                levels = c("monoculture", "with T. rossicum", "with M. elata", "with M. sextelata"))
Ta_1$Nutrient <- factor(Ta_1$Nutrient, levels = c("low", "high"))

Tr_1$Temperature <- factor(Tr_1$Temperature)
Tr_1$Taxa.Interaction <- factor(Tr_1$Taxa.Interaction, 
                                levels = c("monoculture", "with T. atroviride", "with M. elata", "with M. sextelata"))
Tr_1$Nutrient <- factor(Tr_1$Nutrient, levels = c("low", "high"))


data1$Species <- factor(data1$Species)
data1$Nutrient <- factor(data1$Nutrient, levels = c("low", "high"))
data1$Temperature <- factor(data1$Temperature, levels = c("control", "heat"))

Biomass_mono20$Species <- factor(Biomass_mono20$Species)
Biomass_mono20$Nutrient <- factor(Biomass_mono20$Nutrient, levels = c("low", "high"))


data2$Species <- factor(data2$Species)
data2$Nutrient <- factor(data2$Nutrient, levels = c("low", "high"))

data3$Nutrient <- factor(data3$Nutrient, levels = c("low", "high"))
data3$Temperature <- factor(data3$Temperature, levels = c("control", "heat"))
data3$Culture <- factor(data3$Culture, levels = c("mono", "pairwise"))




# figure 2A Baseline growth rate (monoculture, 20)

pd = position_dodge(width = 0.8)
mono20_growth.rate <- ggplot(data2, aes(x= Species, y= growth.rate, fill = Nutrient))+
  geom_boxplot(outlier.size = 0.5, outlier.color = "black", position=pd, width=0.5, lwd = 0.1)+
  geom_jitter(position = pd, size=0.5, alpha=0.5)+
  labs(x="Fungal species", y="Hyphal extension rate (mm/h)")+
  coord_cartesian(ylim = c(0, 0.55))+
  theme_bw()+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.text.x = element_text(size = 10, face = "italic"))+
  scale_fill_manual(values = c("white", "grey"))+
  coord_cartesian(ylim = c(0,0.5)) 
mono20_growth.rate

# figure 2B Fungal hyphae biomass (monoculture, 20)

pd = position_dodge(width = 0.8)
mono20_biomass <- ggplot(Biomass_mono20, aes(x=Species, y=LogBiomass, fill=Nutrient))+
  geom_boxplot(outlier.size = 0.5, outlier.color = "black",position=pd, width=0.5, lwd=0.1)+
  geom_jitter(position=pd, size = 0.5, alpha=0.5)+
  labs(x="Fungal species", y="Fungal hyphae biomass (log_scale, mg)")+
  coord_cartesian(ylim = c(0, 2.3))+
  theme_bw()+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.text.x = element_text(size = 10, face = "italic"))+
  scale_fill_manual(values = c("white", "grey"))
mono20_biomass

plots <- ggarrange(mono20_growth.rate, mono20_biomass, ncol=2, common.legend = TRUE, 
                   labels = c("A", "B"),
                   legend="right")
plots

ggsave('figure 2.png', plot = plots,
       height = 10, width = 22, units = "cm", dpi = 600)




# figure 3 radial growth dynamics

pd <- position_dodge(0.45)
plotA<-ggplot(Me_1, aes(x=as.numeric(Time_point), y= radius, color=Temperature, shape=Nutrient)) + 
  geom_jitter(alpha=0.07, width=0.1)+
  geom_point(stat="summary", fun="mean", size=2, position=pd) + 
  geom_errorbar(stat="summary", fun.data="mean_se", fun.args = list(mult = 1.96), width=0, position=pd)+
  facet_wrap(~Taxa.Interaction, nrow=1)+
  scale_shape_manual(values= c(16, 17))+
  scale_color_manual(values=c("#4682B4", "#B22222"))+
  theme_bw()+
  theme()+
  xlab("Days")+ylab("M. elata \n fungal radial growth (mm)")+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))+
  stat_summary(fun=mean, geom="line", position=pd, alpha=0.1)
plotA

plotB<-ggplot(Ms_1, aes(x=as.numeric(Time_point), y= radius, color=Temperature, shape=Nutrient)) + 
  geom_jitter(alpha=0.07, width=0.1)+
  geom_point(stat="summary", fun="mean", size=2, position=pd) + 
  geom_errorbar(stat="summary", fun.data="mean_se", fun.args = list(mult = 1.96), width=0, position=pd)+
  facet_wrap(~Taxa.Interaction, nrow=1)+
  scale_shape_manual(values= c(16, 17))+
  scale_color_manual(values=c("#4682B4", "#B22222"))+
  theme_bw()+
  theme()+
  xlab("Days ")+ylab("M. sextelata \n fungal radial growth (mm) ")+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))+
  stat_summary(fun=mean, geom="line", position=pd, alpha=0.1)
plotB


plotC<-ggplot(Ta_1, aes(x=as.numeric(Time_point), y= radius, color=Temperature, shape=Nutrient)) + 
  geom_jitter(alpha=0.07, width=0.1)+
  geom_point(stat="summary", fun="mean", size=2, position=pd) + 
  geom_errorbar(stat="summary", fun.data="mean_se", fun.args = list(mult = 1.96), width=0, position=pd)+
  facet_wrap(~Taxa.Interaction, nrow=1)+
  scale_shape_manual(values= c(16, 17))+
  scale_color_manual(values=c("#4682B4", "#B22222"))+
  theme_bw()+
  theme()+
  xlab("Days")+ylab("T. atroviride \n fungal radial growth (mm)")+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))+
  stat_summary(fun=mean, geom="line", position=pd, alpha=0.1)
plotC

plotD<-ggplot(Tr_1, aes(x=as.numeric(Time_point), y= radius, color=Temperature, shape=Nutrient)) + 
  geom_jitter(alpha=0.07, width=0.1)+
  geom_point(stat="summary", fun="mean", size=2, position=pd) + 
  geom_errorbar(stat="summary", fun.data="mean_se", fun.args = list(mult = 1.96), width=0, position=pd)+
  facet_wrap(~Taxa.Interaction, nrow=1)+
  scale_shape_manual(values= c(16, 17))+
  scale_color_manual(values=c("#4682B4", "#B22222"))+
  theme_bw()+
  theme()+
  xlab("Days")+ylab("T. rossicum \n fungal radial growth (mm)")+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))+
  stat_summary(fun=mean, geom="line", position=pd, alpha=0.1)
plotD

# combine plots
plots <- ggarrange(plotA, plotB, plotC, plotD, ncol=1, common.legend = TRUE, 
                   labels = c("A", "B", "C", "D"),
                   legend="right")
plots
# save figures

ggsave('figure 3.png', plot = plots,
       height = 25, width = 25, units = "cm", dpi = 600)




# figure 4&S2 resistance and recovery

eff1 <-read.csv("cohens_d_mono&pairs.csv", header = T)

eff2 <- read.csv("cohens_d_M. elata.csv", header = T)
eff3 <- read.csv("cohens_d_M. sextelata.csv", header = T)
eff4 <- read.csv("cohens_d_T. atroviride.csv", header = T)
eff5 <- read.csv("cohens_d_T. rossicum.csv", header = T)


eff1$Culture <- factor(eff1$Culture, levels = c("monocultures", "pairwise cultures"))
eff1$Nutrient <- factor(eff1$Nutrient, levels = c("low", "high"))
eff1$Response <- factor(eff1$Response, levels = c("resistance", "recovery"))

eff2$Nutrient <- factor(eff2$Nutrient, levels = c("low", "high"))
eff2$Response <- factor(eff2$Response, levels = c("resistance", "recovery"))
eff2$Competitor <- factor(eff2$Competitor, levels = c("none", "M. sextelata", "T. atroviride", "T. rossicum"))
eff2$Culture <- factor(eff2$Culture, levels = c("monoculture", "pairwise culture"))

eff3$Nutrient <- factor(eff3$Nutrient, levels = c("low", "high"))
eff3$Response <- factor(eff3$Response, levels = c("resistance", "recovery"))
eff3$Competitor <- factor(eff3$Competitor, levels = c("none", "M. elata", "T. atroviride", "T. rossicum"))
eff3$Culture <- factor(eff3$Culture, levels = c("monoculture", "pairwise culture"))

eff4$Nutrient <- factor(eff4$Nutrient, levels = c("low", "high"))
eff4$Response <- factor(eff4$Response, levels = c("resistance", "recovery"))
eff4$Competitor <- factor(eff4$Competitor, levels = c("none", "M. elata", "M. sextelata", "T. rossicum"))
eff4$Culture <- factor(eff4$Culture, levels = c("monoculture", "pairwise culture"))

eff5$Nutrient <- factor(eff5$Nutrient, levels = c("low", "high"))
eff5$Response <- factor(eff5$Response, levels = c("resistance", "recovery"))
eff5$Competitor <- factor(eff5$Competitor, levels = c("none", "M. elata", "M. sextelata", "T. atroviride"))
eff5$Culture <- factor(eff5$Culture, levels = c("monoculture", "pairwise culture"))


# facet by response
p1 <-ggplot(eff1, aes(x=Nutrient , y=Cohens_d, shape = Culture))+
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                position = position_dodge(0.5),
                width = 0.05, alpha = 0.6, color = "grey30") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha=0.6) +
  geom_point(size=4,position = position_dodge(0.5), alpha=0.85, color = "grey30")+
  facet_wrap(~Response, ncol=2)+
  xlab ("Nutrient concentration")+
  ylab ("Cohen's d \u00B1 95% CI")+
  coord_cartesian(ylim = c(-2, 2))+
  theme_bw()+
  theme(text = element_text(size=12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
p1

p2 <-ggplot(eff2, aes(x=Nutrient , y=Cohens_d, color = Competitor, shape = Culture))+
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                position = position_dodge(0.75),
                width = 0.05, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha=0.6) +
  geom_point(size=4,position = position_dodge(0.75), alpha=0.85)+
  scale_color_manual(values=c("#F8766D","#7CAE00","#00BFC4", "#C77CFF"))+
  facet_wrap(~Response, ncol=2)+
  xlab ("Nutrient concentration")+
  ylab ("Cohen's d \u00B1 95% CI")+
  labs(title = "M. elata")+
  coord_cartesian(ylim = c(-21, 12))+
  theme_bw()+
  theme(text = element_text(size=12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
p2


p3 <-ggplot(eff3, aes(x=Nutrient , y=Cohens_d, color = Competitor, shape = Culture))+
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                position = position_dodge(0.75),
                width = 0.05, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha=0.6) +
  geom_point(size=4,position = position_dodge(0.75), alpha=0.85)+
  scale_color_manual(values=c("#7CAE00","#F8766D","#00BFC4", "#C77CFF"))+
  facet_wrap(~Response, ncol=2)+
  xlab ("Nutrient concentration")+
  ylab ("Cohen's d \u00B1 95% CI")+
  labs(title = "M. sextelata")+
  coord_cartesian(ylim = c(-12, 12))+
  theme_bw()+
  theme(text = element_text(size=12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
p3


p4 <-ggplot(eff4, aes(x=Nutrient , y=Cohens_d, color = Competitor, shape = Culture))+
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                position = position_dodge(0.75),
                width = 0.05, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha=0.6) +
  geom_point(size=4,position = position_dodge(0.75), alpha=0.85)+
  scale_color_manual(values=c("#00BFC4","#F8766D","#7CAE00","#C77CFF"))+
  facet_wrap(~Response, ncol=2)+
  xlab ("Nutrient concentration")+
  ylab ("Cohen's d \u00B1 95% CI")+
  labs(title = "T. atroviride")+
  coord_cartesian(ylim = c(-12, 12))+
  theme_bw()+
  theme(text = element_text(size=12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
p4


p5 <-ggplot(eff5, aes(x=Nutrient , y=Cohens_d, color = Competitor, shape = Culture))+
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                position = position_dodge(0.75),
                width = 0.05, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha=0.6) +
  geom_point(size=4,position = position_dodge(0.75), alpha=0.85)+
  scale_color_manual(values=c("#C77CFF","#F8766D","#7CAE00","#00BFC4"))+
  facet_wrap(~Response, ncol=2)+
  xlab ("Nutrient concentration")+
  ylab ("Cohen's d \u00B1 95% CI")+
  labs(title = "T. rossicum")+
  coord_cartesian(ylim = c(-12, 12))+
  theme_bw()+
  theme(text = element_text(size=12),
        strip.text = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
p5

# combine plots
plots <- ggarrange(p2, p3, p4, p5, ncol=2, nrow = 2,
                   labels = c("A", "B", "C", "D"),
                   legend="right")
plots


# save figures
ggsave('figure S2.png', plot = p1,
       height = 10, width = 18, units = "cm", dpi = 600) 
ggsave('figure 4.png', plot = plots,
       height = 10, width = 20, units = "cm", dpi = 600) 




# figure S1 the dry biomass of fungi in monocultures and pairwise cultures
Biomass <- ggplot(data3, aes(x=Nutrient, y=LogBiomass, fill=Temperature))+
  geom_boxplot(outlier.size = 1, alpha=0.8)+
  facet_wrap(~Culture)+
  labs(x="Nutrient concentration", y="Fungal hyphae biomass (log_scale, mg)")+
  scale_fill_manual(values=c("#4682B4", "#B22222"))+
  coord_cartesian(ylim = c(0, 2.3))+
  theme_bw()+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        strip.text.x = element_text(size=12),
        legend.text = element_text(size=12),
        axis.text.x = element_text(size = 12))
Biomass


ggsave('figure S1.png', plot = Biomass,
       height = 10, width = 18, units = "cm", dpi = 600) 

