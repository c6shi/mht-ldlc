cens_at_1 <- clean_df %>%
  filter(C_LDLRESU1 == 1 & C_LDLRESU3 == 1 & C_LDLRESU4 == 1 & C_LDLRESU5 == 1 & C_LDLRESU6 == 1 & C_LDLRESU7 == 1) %>%
  select(starts_with("C_LDLRESU"))

skip_at_1 <- clean_df %>%
  filter(C_LDLRESU1 == 1 & (C_LDLRESU3 == 0 | C_LDLRESU4 == 0 | C_LDLRESU5 == 0 | C_LDLRESU6 == 0 | C_LDLRESU7 == 0)) %>%
  select(starts_with("C_LDLRESU"))

all_at_3 <- clean_df %>%
  anti_join(cens_at_1)

cens_at_3 <- all_at_3 %>%
  filter(C_LDLRESU3 == 1 & C_LDLRESU4 == 1 & C_LDLRESU5 == 1 & C_LDLRESU6 == 1 & C_LDLRESU7 == 1) %>%
  select(starts_with("C_LDLRESU")) 

skip_at_3 <- all_at_3 %>%
  filter(C_LDLRESU3 == 1 & (C_LDLRESU4 == 0 | C_LDLRESU5 == 0 | C_LDLRESU6 == 0 | C_LDLRESU7 == 0)) %>%
  select(starts_with("C_LDLRESU"))

all_at_4 <- all_at_3 %>% 
  anti_join(cens_at_3)

cens_at_4 <- all_at_4 %>%
  filter(C_LDLRESU4 == 1 & C_LDLRESU5 == 1 & C_LDLRESU6 == 1 & C_LDLRESU7 == 1) %>%
  select(starts_with("C_LDLRESU")) 

skip_at_4 <- all_at_4 %>%
  filter(C_LDLRESU4 == 1 & (C_LDLRESU5 == 0 | C_LDLRESU6 == 0 | C_LDLRESU7 == 0)) %>%
  select(starts_with("C_LDLRESU"))

all_at_5 <- all_at_4 %>%
  anti_join(cens_at_4)

cens_at_5 <- all_at_5 %>%
  filter(C_LDLRESU5 == 1 & C_LDLRESU6 == 1 & C_LDLRESU7 == 1) %>%
  select(starts_with("C_LDLRESU")) 

skip_at_5 <- all_at_5 %>%
  filter(C_LDLRESU5 == 1 & (C_LDLRESU6 == 0 | C_LDLRESU7 == 0)) %>%
  select(starts_with("C_LDLRESU"))

all_at_6 <- all_at_5 %>%
  anti_join(cens_at_5)

cens_at_6 <- all_at_6 %>%
  filter(C_LDLRESU6 == 1 & C_LDLRESU7 == 1) %>%
  select(starts_with("C_LDLRESU")) 

skip_at_6 <- all_at_6 %>%
  filter(C_LDLRESU6 == 1 & C_LDLRESU7 == 0) %>%
  select(starts_with("C_LDLRESU"))

all_at_7 <- all_at_6 %>%
  anti_join(cens_at_6)

cens_at_7 <- all_at_7 %>%
  filter(C_LDLRESU7 == 1) %>%
  select(starts_with("C_LDLRESU")) 

table(clean_df$C_LDLRESU4)
table(clean_df$C_LDLRESU7)

table(clean_df$D_MHT1)
table(clean_df$MHT1)
table(clean_df$D_TVCOV1)

noninit_at_2 <- all_at_3 %>%
  filter(MHT1 == 0 & D_MHT2 == 0)

table(all_at_3$D_MHT2)
table(noninit_at_2$MHT2)
table(all_at_3$D_TVCOV2)

noninit_at_3 <- all_at_3 %>%
  filter(MHT1 == 0 & MHT2 == 0 & D_MHT3 == 0)

table(all_at_3$D_MHT3)
table(noninit_at_3$MHT3)
table(all_at_3$D_TVCOV3)

noninit_at_4 <- all_at_4 %>%
  filter(MHT1 == 0 & MHT2 == 0 & MHT3 == 0 & D_MHT4 == 1)

table(all_at_4$D_MHT4)
table(noninit_at_4$MHT4)
table(all_at_4$D_TVCOV4)

noninit_at_5 <- all_at_5 %>%
  filter(MHT1 == 0 & MHT2 == 0 & MHT3 == 0 & MHT4 == 0 & D_MHT5 == 1)

table(all_at_5$D_MHT5)
table(noninit_at_5$MHT5)
table(all_at_5$D_TVCOV5)

noninit_at_6 <- all_at_6 %>%
  filter(MHT1 == 0 & MHT2 == 0 & MHT3 == 0 & MHT4 == 0 & MHT5 == 0 & D_MHT6 == 1)

table(all_at_6$D_MHT6)
table(noninit_at_6$MHT6)
table(all_at_6$D_TVCOV6)

noninit_at_7 <- all_at_7 %>%
  filter(MHT1 == 0 & MHT2 == 0 & MHT3 == 0 & MHT4 == 0 & MHT5 == 0 & MHT6 == 0 & D_MHT7 == 1)

table(all_at_7$D_MHT7)
table(noninit_at_7$MHT7)
table(all_at_7$D_TVCOV7)

non_users <- clean_df %>% 
  filter(MHT1 == 0 & MHT2 == 0 & MHT3 == 0 & MHT4 == 0 & MHT5 == 0 & MHT6 == 0 & MHT7 == 0)

any_users <- clean_df%>%
  filter(MHT1 == 1 | MHT2 == 1 | MHT3 == 1 | MHT4 == 1 | MHT5 == 1 | MHT6 == 1 | MHT7 == 1)

clean_df %>%
  summarize(
    mean_age = mean(AGE), 
    sd_age = sd(AGE),
    mean_height = mean(HEIGHT0),
    sd_height = sd(HEIGHT0), 
    mean_weight = mean(WEIGHT0),
    sd_weight = sd(WEIGHT0),
    mean_LDL = mean(LDLRESU0),
    sd_LDL = sd(LDLRESU0),
    num_statin = sum(CHOLST10),
    prop_statin = mean(CHOLST10),
    num_insulin = sum(INSULIN0),
    prop_insulin = mean(INSULIN0),
    sum_black = sum(`RACE(1) Black/African American`),
    sum_chinese = sum(`RACE(2) Chinese/Chinese American`),
    sum_japanese = sum(`RACE(3) Japanese/Japanese American`),
    sum_hispanic = sum(`RACE(5) Hispanic`),
    sum_white = n() - sum_black - sum_chinese - sum_japanese - sum_hispanic
  )

non_users %>%
  summarize(
    mean_age = mean(AGE), 
    sd_age = sd(AGE),
    mean_height = mean(HEIGHT0),
    sd_height = sd(HEIGHT0), 
    mean_weight = mean(WEIGHT0),
    sd_weight = sd(WEIGHT0),
    mean_LDL = mean(LDLRESU0),
    sd_LDL = sd(LDLRESU0),
    num_statin = sum(CHOLST10),
    prop_statin = mean(CHOLST10),
    num_insulin = sum(INSULIN0),
    prop_insulin = mean(INSULIN0),
    sum_black = sum(`RACE(1) Black/African American`),
    sum_chinese = sum(`RACE(2) Chinese/Chinese American`),
    sum_japanese = sum(`RACE(3) Japanese/Japanese American`),
    sum_hispanic = sum(`RACE(5) Hispanic`),
    sum_white = n() - sum_black - sum_chinese - sum_japanese - sum_hispanic
  )

any_users %>%
  summarize(
    mean_age = mean(AGE), 
    sd_age = sd(AGE),
    mean_height = mean(HEIGHT0),
    sd_height = sd(HEIGHT0), 
    mean_weight = mean(WEIGHT0),
    sd_weight = sd(WEIGHT0),
    mean_LDL = mean(LDLRESU0),
    sd_LDL = sd(LDLRESU0),
    num_statin = sum(CHOLST10),
    prop_statin = mean(CHOLST10),
    num_insulin = sum(INSULIN0),
    prop_insulin = mean(INSULIN0),
    sum_black = sum(`RACE(1) Black/African American`),
    sum_chinese = sum(`RACE(2) Chinese/Chinese American`),
    sum_japanese = sum(`RACE(3) Japanese/Japanese American`),
    sum_hispanic = sum(`RACE(5) Hispanic`),
    sum_white = n() - sum_black - sum_chinese - sum_japanese - sum_hispanic
  )
