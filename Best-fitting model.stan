data {

  // Input data 
  int N;                                      // number of calendar days
  int D;                                      // number of study sites
  int Y1;                                     // number of study years
  int sampling_num_1;                         // number of sampling events: site 1
  int sampling_num_2;                         // number of sampling events: site 2
  int sampling_num_3;                         // number of sampling events: site 3
  int sampling_num_4;                         // number of sampling events: site 4
  int sampling_days_1[sampling_num_1];        // indices for days when sampling was conducted: site 1
  int sampling_days_2[sampling_num_2];        // indices for days when sampling was conducted: site 2
  int sampling_days_3[sampling_num_3];        // indices for days when sampling was conducted: site 3
  int sampling_days_4[sampling_num_4];        // indices for days when sampling was conducted: site 4
  int sampled_nymph_counts_1[sampling_num_1]; // observed nymph counts: site 1
  int sampled_nymph_counts_2[sampling_num_2]; // observed nymph counts: site 2
  int sampled_nymph_counts_3[sampling_num_3]; // observed nymph counts: site 3 
  int sampled_nymph_counts_4[sampling_num_4]; // observed nymph counts: site 4 
  int sampled_adult_counts_1[sampling_num_1]; // observed adult counts: site 1
  int sampled_adult_counts_2[sampling_num_2]; // observed adult counts: site 2
  int sampled_adult_counts_3[sampling_num_3]; // observed adult counts: site 3
  int sampled_adult_counts_4[sampling_num_4]; // observed adult counts: site 4
  
  int no_egg_per_tick;           // number of eggs per engorged female adult tick  
  
  real tick_death_E;             // baseline egg mortality
  real tick_death_L_2;           // baseline fed larva mortality
  real tick_death_N_2;           // baseline fed nymph mortality
  real tick_death_A_2;           // baseline fed adult mortality
  real tick_back_death_L_1;      // baseline unfed or questing larva mortality
  real tick_back_death_N_1;      // baseline unfed or questing nymph mortality   
  real tick_back_death_A_1;      // baseline unfed or questing adult mortality
  
  real c_rate_L;                 // baseline host contact rate for larvae
  real c_rate_N;                 // baseline host contact rate for nymphs
  real c_rate_A;                 // baseline host contact rate for adults
  
  real moulting_var;             // assumed variance of the gamma distribution describing the functional relationship between moulting and a given climatic condition
  real eclosion_var;             // assumed variance of the gamma distribution describing the functional relationship between egg-hatching and a given climatic condition
  real oviposition_var;          // assumed variance of the gamma distribution describing the functional relationship between egg-laying and a given climatic condition

  // Indicator allowing developmental processes (1: allowed, 0: not allowed)
  vector[N] developmental_switch;
  matrix[N,Y1] contact_switch_1;
  matrix[N,Y1] contact_switch_2;
  matrix[N,Y1] questing_switch;
  matrix[N,Y1] moult_switch_1;
  matrix[N,Y1] moult_switch_2;

  // Daily questing rates (see Supplementary Methods and Results for details on their estimation)  
  matrix[N,D] env_defined_questing_N;
  matrix[N,D] env_defined_questing_A;
 
  // Daily saturation deficit and temperature (smoothed with a Gaussian kernel of 21 days) 
  matrix[N,D] SD;
  matrix[N,D] temp;

}

// Parameters to be estimated 
parameters {
  real<lower = 0, upper = 10> overdisp_N;                 // overdispersion parameter 
  real<lower = 0, upper = 10> overdisp_A;                 // overdispersion parameter 
  real<lower = 0, upper = 0.1428571> questing_scaling;    // questing scaling
  real<lower = 0, upper = 1/0.09> contact_scaling[D];     // scaling parameter for host contact by region
  real<lower = 0, upper = 27.2654> moulting_mu;           // moulting peak
  real<lower = 0, upper = 13.737674> eclosion_mu;         // eclosion peak
  real<lower = 0, upper = 13.737674> oviposition_mu;      // oviposition peak
  real<lower = 0, upper = 0.05657455> moulting_L_scaling; // larva moulting periodicity
  real<lower = 0, upper = 0.04275308> moulting_N_scaling; // nymph moulting periodicity
  real<lower = 0, upper = 0.06626606> eclosion_scaling;   // eclosion periodicity
  real<lower = 0, upper = 0.1050837> oviposition_scaling; // oviposition periodicity
}


model {
  
   matrix[D, N] Ns_q_predicted;
   matrix[D, N] As_q_predicted;
   
   for(d in 1:D) {
     
    row_vector[N] E; 
    row_vector[N] Ls_u;
    row_vector[N] Ls_q;
    matrix[N,Y1] Ls_f_1;
    matrix[N,Y1] Ls_f_2;
    matrix[N,Y1] Ns_u_1;
    matrix[N,Y1] Ns_u_2;
    row_vector[N] Ns_q;
    matrix[N,Y1] Ns_f_1;
    matrix[N,Y1] Ns_f_2;
    matrix[N,Y1] As_u_1;
    matrix[N,Y1] As_u_2;
    row_vector[N] As_q;
    row_vector[N] As_f;
    
    // Initial population values
    // The maximum observed number of nymphs was scaled up for each life stage according to the hypothetical ratio reported by Randolph. 
    // It was assumed that the ratio between unfed, questing, and fed ticks is on average 1 in each life stage. 
    E[1] = 4262500*0.05;             
    Ls_u[1] = 4262500*0.05;
    Ls_q[1] = 4262500*0.05;
    Ls_f_1[1, ] = to_row_vector(rep_vector(0, Y1));
    Ls_f_2[1, ] = to_row_vector(rep_vector(0, Y1));
    Ls_f_1[1,1] = 4262500*0.05;
    Ns_u_1[1, ] = to_row_vector(rep_vector(0, Y1));
    Ns_u_2[1, ] = to_row_vector(rep_vector(0, Y1));
    Ns_u_1[1,1] = 4262500*0.05*0.10;
    Ns_q[1] = 4262500*0.05*0.10;
    Ns_f_1[1, ] = to_row_vector(rep_vector(0, Y1));
    Ns_f_2[1, ] = to_row_vector(rep_vector(0, Y1));
    Ns_f_1[1,1] = 4262500*0.05*0.10;
    As_u_1[1, ] = to_row_vector(rep_vector(0, Y1));
    As_u_2[1, ] = to_row_vector(rep_vector(0, Y1));
    As_u_1[1,1] = 4262500*0.05*0.10*0.2;
    As_q[1] = 4262500*0.05*0.10*0.20;
    As_f[1] = 4262500*0.05*0.10*0.20*0.5;
    
    // Parameter reparameterisation 
    real scaled_contact_L = c_rate_L*contact_scaling[d];
    real scaled_contact_N = c_rate_N*contact_scaling[d];
    real scaled_contact_A = c_rate_A*contact_scaling[d];
    
    real gamma_moulting_shape = ((2*moulting_var+moulting_mu^2)+sqrt((2*moulting_var+moulting_mu^2)^2-4*moulting_var^2))/(2*moulting_var);
    real gamma_moulting_scale = (-moulting_mu+sqrt(moulting_mu^2+4*moulting_var))/2;
    real gamma_eclosion_shape = ((2*eclosion_var+eclosion_mu^2)+sqrt((2*eclosion_var+eclosion_mu^2)^2-4*eclosion_var^2))/(2*eclosion_var);
    real gamma_eclosion_scale = (-eclosion_mu+sqrt(eclosion_mu^2+4*eclosion_var))/2;
    real gamma_oviposition_shape = ((2*oviposition_var+oviposition_mu^2)+sqrt((2*oviposition_var+oviposition_mu^2)^2-4*oviposition_var^2))/(2*oviposition_var);
    real gamma_oviposition_scale = (-oviposition_mu+sqrt(oviposition_mu^2+4*oviposition_var))/2;

    for(t in 2:N) {
     
     real env_defined_moulting_L = moulting_L_scaling*exp(gamma_lpdf(temp[t, d] | gamma_moulting_shape, 1/gamma_moulting_scale))/exp(gamma_lpdf(moulting_mu | gamma_moulting_shape, 1/gamma_moulting_scale));
     real env_defined_moulting_N = moulting_N_scaling*exp(gamma_lpdf(temp[t, d] | gamma_moulting_shape, 1/gamma_moulting_scale))/exp(gamma_lpdf(moulting_mu | gamma_moulting_shape, 1/gamma_moulting_scale));
     real env_defined_eclosion = eclosion_scaling*exp(gamma_lpdf(SD[t, d] | gamma_eclosion_shape, 1/gamma_eclosion_scale))/exp(gamma_lpdf(eclosion_mu | gamma_eclosion_shape, 1/gamma_eclosion_scale)) ;
     real env_defined_oviposition = oviposition_scaling*exp(gamma_lpdf(SD[t, d] | gamma_oviposition_shape, 1/gamma_oviposition_scale))/exp(gamma_lpdf(oviposition_mu | gamma_oviposition_shape, 1/gamma_oviposition_scale)) ;

     real tick_death_L_1 = tick_back_death_L_1*(1 + (Ls_u[t-1] + Ls_q[t-1])/(213125*2));                           // daily per capita mortality rate of unfed or questing larvae accounting for population density 
     real tick_death_N_1 = tick_back_death_N_1*(1 + (sum(Ns_u_1[t-1,] + Ns_u_2[t-1,]) + Ns_q[t-1])/(21312.5*2));   // daily per capita mortality rate of unfed or questing nymphs accounting for population density 
     real tick_death_A_1 = tick_back_death_A_1*(1 + (sum(As_u_1[t-1,] + As_u_2[t-1,]) + As_q[t-1])/(2131.25*2));   // daily per capita mortality rate of unfed or questing nymphs accounting for population density 
    
     real oviposition = developmental_switch[t]*env_defined_oviposition;       // daily per capita oviposition rate 
     real eclosion = developmental_switch[t]*env_defined_eclosion;             // daily per capita eclosion rate 
     real moult_L = developmental_switch[t]*env_defined_moulting_L;            // daily per capita rate of moulting from larvae to nymphs 
     real moult_N = developmental_switch[t]*env_defined_moulting_N;            // daily per capita rate of moulting from nymphs to adults 
     
     real questing_rate_L = questing_scaling*env_defined_questing_N[t, d];     // daily questing rate for larvae
     real questing_rate_N_1 = questing_scaling*env_defined_questing_N[t, d];   // daily questing rate for nymphs that moulted in summer     
     real questing_rate_N_2 = questing_scaling*env_defined_questing_N[t, d];   // daily questing rate for nymphs that moulted in spring   
     real questing_rate_A_1 = questing_scaling*env_defined_questing_A[t, d];   // daily questing rate for adults that moulted in summer  
     real questing_rate_A_2 = questing_scaling*env_defined_questing_A[t, d];   // daily questing rate for adults that moulted in spring   
     
     // Daily host contact rate in spring or summer. The contact rate for adults are directly written below when transitions are made. 
     row_vector[Y1] contact_L_1 = scaled_contact_L*contact_switch_1[t, ];      // daily host contact rate in spring for larvae 
     row_vector[Y1] contact_L_2 = scaled_contact_L*contact_switch_2[t, ];      // daily host contact rate in summer for larvae
     row_vector[Y1] contact_N_1 = scaled_contact_N*contact_switch_1[t, ];      // daily host contact rate in spring for nymphs
     row_vector[Y1] contact_N_2 = scaled_contact_N*contact_switch_2[t, ];      // daily host contact rate in summer for nymphs

     // Daily moulting rate in spring or summer. 
     row_vector[Y1] moult_L_1 = moult_L*moult_switch_1[t, ];
     row_vector[Y1] moult_L_2 = moult_L*moult_switch_2[t, ];
     row_vector[Y1] moult_N_1 = moult_N*moult_switch_1[t, ];
     row_vector[Y1] moult_N_2 = moult_N*moult_switch_2[t, ];
     
     // Daily questing rate in spring or summer. 
     row_vector[Y1] quest_N_1 = questing_rate_N_1*questing_switch[t, ]; // Ticks that moulted in summer are allowed to begin questing in the spring of the following year.
     row_vector[Y1] quest_A_1 = questing_rate_A_1*questing_switch[t, ]; // Ticks that moulted in summer are allowed to begin questing in the spring of the following year.
     real quest_N_2 = questing_rate_N_2; // Ticks that moulted in spring are allowed to begin questing in the same season according to questing rates. 
     real quest_A_2 = questing_rate_A_2; // Ticks that moulted in spring are allowed to begin questing in the same season according to questing rates. 

     // Compute transition values 
     real As_f_death = As_f[t-1]*(tick_death_A_2);
     real As_f_oviposition = (As_f[t-1] - As_f_death)*oviposition;
     
     real E_death = E[t-1]*tick_death_E;
     real E_eclosion = (E[t-1] - E_death)*eclosion;
     real E_new = As_f_oviposition*no_egg_per_tick;
     
     real Ls_u_death = Ls_u[t-1]*tick_death_L_1;
     real Ls_u_questing = (Ls_u[t-1] - Ls_u_death)*questing_rate_L;
     
     real Ls_q_death = Ls_q[t-1]*tick_death_L_1;
     real Ls_q_after_death = Ls_q[t-1] - Ls_q_death;
     row_vector[Y1] Ls_q_contact_1 = Ls_q_after_death*contact_L_1;
     row_vector[Y1] Ls_q_contact_2 = Ls_q_after_death*contact_L_2;
     real Ls_q_contact = sum(Ls_q_contact_1 + Ls_q_contact_2);

     row_vector[Y1] Ls_f_1_death = Ls_f_1[t-1, ]*tick_death_L_2;
     row_vector[Y1] Ls_f_2_death = Ls_f_2[t-1, ]*tick_death_L_2;
     row_vector[Y1] Ls_f_1_moult = (Ls_f_1[t-1, ] - Ls_f_1_death).*moult_L_2;         // Ls_f_1_moult: Larvae with the spring blood meal. They are allowed to moult from the summer of the same year following "moult_L_2". 
     row_vector[Y1] Ls_f_2_moult;
     Ls_f_2_moult[1:14] = (Ls_f_2[t-1, 1:14] - Ls_f_2_death[1:14]).*moult_L_1[2:15];  // Ls_f_2_moult: Larvae with the summer blood meal. They are allowed to moult from the spring of the follwing year following "moult_L_1". 
     Ls_f_2_moult[Y1] = 0;
     
     row_vector[Y1] Ls_f_1_change = Ls_q_contact_1 - Ls_f_1_death - Ls_f_1_moult;
     row_vector[Y1] Ls_f_2_change = Ls_q_contact_2 - Ls_f_2_death - Ls_f_2_moult;

     row_vector[Y1] Ns_u_1_death = Ns_u_1[t-1,]*tick_death_N_1;
     row_vector[Y1] Ns_u_2_death = Ns_u_2[t-1,]*tick_death_N_1;
     row_vector[Y1] Ns_u_1_quest;                                                     
     Ns_u_1_quest[1:14] = (Ns_u_1[t-1, 1:14] - Ns_u_1_death[1:14]).*quest_N_1[2:15];  // Ns_u_1_quest: Nymphs that moulted in summer (designated as '1' because they had the blood meal in spring). They are allowed to begin questing in the spring of the following year. 
     Ns_u_1_quest[Y1] = 0;
     row_vector[Y1] Ns_u_2_quest = (Ns_u_2[t-1, ] - Ns_u_2_death)*quest_N_2;          // Ns_u_2_quest: Nymphs that moulted in spring (designated as '2' because they had the blood meal in the summer of the previous year). They are allowed to begin questing in the same season according to questing rates. 

     row_vector[Y1] Ns_u_1_change = Ls_f_1_moult - Ns_u_1_death - Ns_u_1_quest;
     row_vector[Y1] Ns_u_2_change = Ls_f_2_moult - Ns_u_2_death - Ns_u_2_quest;

     real Ns_q_death = Ns_q[t-1]*tick_death_N_1;
     real Ns_q_after_death = Ns_q[t-1] - Ns_q_death;
     row_vector[Y1] Ns_q_contact_1 = Ns_q_after_death*contact_N_1;
     row_vector[Y1] Ns_q_contact_2 = Ns_q_after_death*contact_N_2;
     real Ns_q_contact = sum(Ns_q_contact_1 + Ns_q_contact_2);

     row_vector[Y1] Ns_f_1_death = Ns_f_1[t-1, ]*tick_death_N_2;
     row_vector[Y1] Ns_f_2_death = Ns_f_2[t-1, ]*tick_death_N_2;
     row_vector[Y1] Ns_f_1_moult = (Ns_f_1[t-1, ] - Ns_f_1_death).*moult_N_2;         // Ls_f_1_moult: Larvae with the spring blood meal. They are allowed to moult from the summer of the same year following "moult_L_2".
     row_vector[Y1] Ns_f_2_moult;
     Ns_f_2_moult[1:14] = (Ns_f_2[t-1, 1:14] - Ns_f_2_death[1:14]).*moult_N_1[2:15];  // Ls_f_2_moult: Larvae with the summer blood meal. They are allowed to moult from the spring of the follwing year following "moult_L_1". 
     Ns_f_2_moult[Y1] = 0;
     
     row_vector[Y1] Ns_f_1_change = Ns_q_contact_1 - Ns_f_1_death - Ns_f_1_moult;
     row_vector[Y1] Ns_f_2_change = Ns_q_contact_2 - Ns_f_2_death - Ns_f_2_moult;

     row_vector[Y1] As_u_1_death = As_u_1[t-1,]*tick_death_A_1;
     row_vector[Y1] As_u_2_death = As_u_2[t-1,]*tick_death_A_1;
     row_vector[Y1] As_u_1_quest;         
     As_u_1_quest[1:14] = (As_u_1[t-1, 1:14] - As_u_1_death[1:14]).*quest_N_1[2:15];  // As_u_1_quest: Adults that moulted in summer (designated as '1' because they had the blood meal in spring). They are allowed to begin questing in the spring of the following year. 
     As_u_1_quest[Y1] = 0;
     row_vector[Y1] As_u_2_quest = (As_u_2[t-1, ] - As_u_2_death)*quest_N_2;          // As_u_2_quest: Adults that moulted in spring (designated as '2' because they had the blood meal in the summer of the previous year). They are allowed to begin questing in the same season according to questing rates.

     row_vector[Y1] As_u_1_change = Ns_f_1_moult - As_u_1_death - As_u_1_quest;
     row_vector[Y1] As_u_2_change = Ns_f_2_moult - As_u_2_death - As_u_2_quest;

     real As_q_death = As_q[t-1]*tick_death_A_1;
     real As_q_after_death = As_q[t-1] - As_q_death;
     real As_q_contact = As_q_after_death*scaled_contact_A;

     // Make transitions between life stages 
     E[t] = E[t-1] + E_new - E_death - E_eclosion;  
     
     Ls_u[t] = Ls_u[t-1] + E_eclosion - Ls_u_death - Ls_u_questing; 
     Ls_q[t] = Ls_q[t-1] + Ls_u_questing - Ls_q_death - Ls_q_contact;
     
     Ls_f_1[t, ] = Ls_f_1[t-1, ] + Ls_f_1_change;
     Ls_f_2[t, ] = Ls_f_2[t-1, ] + Ls_f_2_change;

     Ns_u_1[t, ] = Ns_u_1[t-1, ] + Ns_u_1_change;
     Ns_u_2[t, ] = Ns_u_2[t-1, ] + Ns_u_2_change;

     Ns_q[t] = Ns_q[t-1] + sum(Ns_u_1_quest + Ns_u_2_quest) - Ns_q_death - Ns_q_contact;
    
     Ns_f_1[t, ] = Ns_f_1[t-1, ] + Ns_f_1_change;
     Ns_f_2[t, ] = Ns_f_2[t-1, ] + Ns_f_2_change;
     
     As_u_1[t, ] = As_u_1[t-1, ] + As_u_1_change;
     As_u_2[t, ] = As_u_2[t-1, ] + As_u_2_change;

     As_q[t] = As_q[t-1] + sum(As_u_1_quest + As_u_2_quest) - As_q_death - As_q_contact;
     As_f[t] = As_f[t-1] + As_q_contact/2 - As_f_death - As_f_oviposition;
  }
  
  Ns_q_predicted[d,] = Ns_q;
  As_q_predicted[d,] = As_q;
  
  }

  overdisp_N ~ uniform(0, 10);
  overdisp_A ~ uniform(0, 10);
  questing_scaling ~ uniform(0, 0.1428571);
  contact_scaling ~ uniform(0, 1/0.09);
  moulting_mu ~ uniform(0, 27.2654);
  eclosion_mu ~ uniform(0, 13.737674);
  oviposition_mu ~ uniform(0, 13.737674);
  moulting_L_scaling ~ uniform(0, 0.05657455);
  moulting_N_scaling ~ uniform(0, 0.04275308);
  eclosion_scaling ~ uniform(0, 0.06626606);
  oviposition_scaling ~ uniform(0, 0.1050837);
 
  row_vector[sampling_num_1] Ns_q_predicted_1;
  row_vector[sampling_num_2] Ns_q_predicted_2;
  row_vector[sampling_num_3] Ns_q_predicted_3;
  row_vector[sampling_num_4] Ns_q_predicted_4;

  row_vector[sampling_num_1] As_q_predicted_1;
  row_vector[sampling_num_2] As_q_predicted_2;
  row_vector[sampling_num_3] As_q_predicted_3;
  row_vector[sampling_num_4] As_q_predicted_4;

  // Collected ticks were assumed to represent 6% of the total questing tick population and covered an area of 300 m². Therefore, the predicted density was divided by 3.
  Ns_q_predicted_1 = Ns_q_predicted[1, sampling_days_1]*0.06/3;
  As_q_predicted_1 = As_q_predicted[1, sampling_days_1]*0.06/3; 
  Ns_q_predicted_2 = Ns_q_predicted[2, sampling_days_2]*0.06/3;
  As_q_predicted_2 = As_q_predicted[2, sampling_days_2]*0.06/3; 
  
  Ns_q_predicted_3 = Ns_q_predicted[3, sampling_days_3]*0.06/3;
  As_q_predicted_3 = As_q_predicted[3, sampling_days_3]*0.06/3; 
  Ns_q_predicted_4 = Ns_q_predicted[4, sampling_days_4]*0.06/3;
  As_q_predicted_4 = As_q_predicted[4, sampling_days_4]*0.06/3; 
     
  sampled_nymph_counts_1 ~ neg_binomial_2(Ns_q_predicted_1, overdisp_N); 
  sampled_nymph_counts_2 ~ neg_binomial_2(Ns_q_predicted_2, overdisp_N); 
  sampled_nymph_counts_3 ~ neg_binomial_2(Ns_q_predicted_3, overdisp_N); 
  sampled_nymph_counts_4 ~ neg_binomial_2(Ns_q_predicted_4, overdisp_N);
  
  sampled_adult_counts_1 ~ neg_binomial_2(As_q_predicted_1, overdisp_A); 
  sampled_adult_counts_2 ~ neg_binomial_2(As_q_predicted_2, overdisp_A); 
  sampled_adult_counts_3 ~ neg_binomial_2(As_q_predicted_3, overdisp_A); 
  sampled_adult_counts_4 ~ neg_binomial_2(As_q_predicted_4, overdisp_A); 
}




