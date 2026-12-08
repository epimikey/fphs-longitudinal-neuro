###********************************************************************
###
### R code for analysis in:
###
### "Grashow R, Leung M et al. Incidence of Neurodegenerative Disease 
### among Former Professional American-Style Football Players"
###
###********************************************************************

###*************
### N: Notes ###
###*************

#' @param type of neurodegenerative outcome (1: AD, 2: vascular dementia, 3: other dementia, 4: PD, 5: ALS, 6: any dementia, 7: any neurodegenerative)
#' @param race race of participant (White, Player of Color)
#' @param age_start age at start of follow-up (2016)
#' @param age_stop age at end of follow-up (event or censored)
#' @param status indicator for neurodegenerative event (1: event, 0: no event)
#' @param lineman indicator for lineman position (lineman, non-lineman)
#' @param no_season categorical variable for number of seasons (<8, 8-12, 13+ years)
#' @param css_q categories for concussion sign and symptoms quartiles

###*********************************
### 1: Required Packages & Setup ###
###*********************************

# install required packages
requiredPackages = c('tidyverse','survival','survminer','splitstackshape','meta')
for (p in requiredPackages) {
  if (!require(p, character.only = TRUE))
    install.packages(p)
  library(p, character.only = TRUE)
}

###**********************
### 2: Survival curve ###
###**********************

# Example survival curve by race
race_surv <- survfit(Surv(age_start, age_stop, status) ~ race, data = (df_survival %>% filter(type==7)))

ggsurvplot(race_surv, data = (df_survival %>% filter(type==7)), 
           xlab ="Age (Years)",
           xlim = c(20, 100),
           break.x.by = 10,
           ylab="Survival",
           ggtheme = theme_minimal(),
           legend.labs = c("White","Player of Color (Black + Other)"),
           title = "Any neurodegenerative incidence by race")

###******************
### 3: Cox models ###
###******************

### loop through the analysis by outcome type
for(i in 1:7){
  df_condition <- df_survival %>% filter(type==i)
  
  ### cox model for primary analysis
  model1 <- coxph(Surv(age_start, age_stop, status) ~ as.factor(race) + as.factor(lineman) + as.factor(no_season) + as.factor(css_q), data=df_condition)
  
  ### cox model for White players
  model2 <- coxph(Surv(age_start, age_stop, status) ~ as.factor(lineman) + as.factor(no_season) + as.factor(css_q), data=(df_condition %>% filter(race=="White")))
  
  ### cox model for Players of color
  model3 <- coxph(Surv(age_start, age_stop, status) ~ as.factor(lineman) + as.factor(no_season) + as.factor(css_q), data=(df_condition %>% filter(race=="Player of Color (Black + Other)")))
  
  ### Extract estimates for the three models
  cox1_summary <- ShowRegTable(model1, exp = TRUE) %>% data.frame()
  cox2_summary <- ShowRegTable(model2, exp = TRUE) %>% data.frame()
  cox3_summary <- ShowRegTable(model3, exp = TRUE) %>% data.frame()
  
  ### Save output in directory
  write.csv(cox1_summary, paste0("cox_",i,"_all.csv"))
  write.csv(cox2_summary, paste0("cox_",i,"_w.csv"))
  write.csv(cox3_summary, paste0("cox_",i,"_nw.csv"))
}

###***********************************
### 4: Effect modification by race ###
###***********************************

# create function to test whether estimates are statistically different
heterogeneity <- function(df){
  m <- metagen(
    HR = log(df$hr), lower = log(df$ll), upper = log(df$ul),
    sm = "HR", common = F, random = T,
    method.tau = "DL",
    method.random.ci = "classic")
  round(m$pval.Q,2)}

# any neurodegenerative
heterogeneity(data.frame(hr=c(1.11, 1.31), ll=c(0.68, 0.71), ul=c(1.82, 2.43)))
heterogeneity(data.frame(hr=c(1.34, 1.60), ll=c(0.81, 0.84), ul=c(2.21, 3.04)))
heterogeneity(data.frame(hr=c(0.52, 1.05), ll=c(0.16, 0.31), ul=c(1.70, 3.55)))
heterogeneity(data.frame(hr=c(1.83, 7.51), ll=c(1.11, 2.93), ul=c(3.00, 19.2)))

# any dementia
heterogeneity(data.frame(hr=c(1.27, 1.11), ll=c(0.73, 0.58), ul=c(2.23, 2.13)))
heterogeneity(data.frame(hr=c(1.34, 1.33), ll=c(0.75, 0.67), ul=c(2.37, 2.61)))
heterogeneity(data.frame(hr=c(0.98, 1.05), ll=c(0.34, 0.31), ul=c(2.82, 3.54)))
heterogeneity(data.frame(hr=c(2.41, 6.88), ll=c(1.37, 2.67), ul=c(4.25, 17.69)))


###***********************************************
### 5: Display incidence rates by age and race ###
###***********************************************

### expand into long format
df_survival_long <- expandRows(df_survival, "time", drop=F)

### drop any with missing race
df_survival_long <- df_survival_long %>% filter(!is.na(race))

### calculate rates by 10-year age groups
ir_age_race <- df_survival_long %>% 
  mutate(fu = sequence(rle(msid)$lengths),
         event = ifelse(time==fu & status==1, 1, 0),
         fu_age = fu + age_start,
         age_group = case_when(
           fu_age<=39 ~ 1,
           fu_age>=40 & fu_age<=49 ~ 2,
           fu_age>=50 & fu_age<=59 ~ 3,
           fu_age>=60 & fu_age<=69 ~ 4,
           fu_age>=70 ~ 5))

summary_ir_age_race <- ir_age_race %>%
  group_by(type, race, age_group) %>%
  summarise(cases = sum(event),
            py = sum(n()),
            rate = round((cases/py*1000),2))

write.csv(summary_ir_age_race, "summary_ir_age_race.csv", row.names = F)
