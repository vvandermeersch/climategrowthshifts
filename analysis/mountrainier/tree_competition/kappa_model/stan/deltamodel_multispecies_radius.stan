data{
    int<lower=0> Nt; // total number of trees
    int<lower=0> Nf; // number of focal tree
    int<lower=0> Nn; // number of neighboring trees (falttened)
    int<lower=0> S; // number of species
    array[Nf] int<lower=0> N; // number of species around each focal tree
    array[Nt] int<lower=0> tree_sp; // tree species
    array[Nt] real<lower=0> ra; // basal radius of trees (*10 cm)
    array[Nf] int<lower=0,upper=Nt> focal_idx; // index of focal tree in tree_sp and ra
    array[Nn] int<lower=0,upper=Nt> neighbor_idx;// index of neighboring trees in tree_sp and ra
    array[Nf] int<lower=0,upper=Nn> focal_neighbor_start_idx;
    array[Nf] int<lower=0,upper=Nn> focal_neighbor_end_idx; // start and end idx of each focal tree's neighbors in neighbor_idx
    array[Nf] real<lower=1e-10> y; // **tree growth (mm)
    matrix<lower=0, upper=1>[S,S] corr; // correlation matrix


    int <lower=0> N_total; // total number of neighbouring species(sum N)
    array[N_total] real<lower=0> b; // **total basal area data of species
    array[N_total] real<lower=0, upper=1> focal_corr; // focal tree's correlation with neighbors (phylo distance, should we use trait distance instead?)
    array[Nf] int<lower=1,upper=N_total> start_idx; // start index of each focal tree
    array[Nf] int<lower=1,upper=N_total> end_idx; // end index of each focal tree
    // can be replaced by radius (2019), radius(2014), the growth should be r2019-r2014
}

transformed data {
   real r0 = 2.5;// baseline radius of neighbors
   //real bf0 = 2; // for a focal tree with a basal area of 2000cm2
   real BA_compet0 = 16; // surrounded by 8 trees of basal area 2000cm2 each
   int N0 = 20; // baseline number of neighbors around each focal tree
   real corr0=0.1; // baseline phylo correlation between focal and neighbors
}

parameters{
    // another parameter eta
    real<lower=0> eta; // radius impact power on competition effect
    real<lower=0> sigma; //*standard deviation of tree growth
    real<lower=0,upper=1> k; // *strength of the species in competition

   real log_y0_mu;
   real<lower=0> log_y0_tau;
   array[S] real y0_raw;

   real log_beta_mu;
   real<lower=0> log_beta_tau;
   array[S] real beta_raw;

   real logodds_r_mu;
   real<lower=0> logodds_r_tau;
   array[S] real logodds_r_raw;
}

transformed parameters{
    array[S] real<lower=1e-10> y0;
    array[S] real<lower=0> beta;
    array[S] real<lower=0,upper=1> r;

    for (i in 1:S) {
        y0[i] = exp(log_y0_mu + y0_raw[i] * log_y0_tau);
        beta[i] = exp(log_beta_mu + beta_raw[i] * log_beta_tau);
        r[i] = inv_logit(logodds_r_mu + logodds_r_tau * logodds_r_raw[i]);
    }

    // real<lower=1e-10> y0 = exp(y0_raw); // baseline growth (mm)
    array[Nf] real baphy; // phelogeny distance
    //array[Nf] real<lower=0> competition; // inter-species competition
    array[Nf] real competition;
    //array[Nf] real<lower=0> avails;//available resources of focal tree
    array[Nf] real avails;
    array[Nf] real mu;

    for (i in 1:Nf){
        //int len = end_idx[i]-start_idx[i]+1; // the length of bn and corrn for each focal tree 
        //vector[len] bn = segment(to_vector(b),start_idx[i],len); // the total BA of each neighboring species of each focal tree
        //vector[len] corrn = segment(to_vector(focal_corr),start_idx[i],len); // each focal tree's correlation with neighbours

        int len = focal_neighbor_end_idx[i]-focal_neighbor_start_idx[i]+1; // the length of bn and corrn for each focal tree 
        array[len] int n_idx = segment(
            neighbor_idx, focal_neighbor_start_idx[i], len
        );

        array[len] int nei_sp = tree_sp[n_idx];
        vector[len] nei_ra = to_vector(ra[n_idx]);

        array[len] int sorted_sp = sort_asc(nei_sp);
        array[len] int temp;
        int n_unique = 0;
        for (j in 1:len) {
            if (j == 1) {
                n_unique += 1;
                temp[n_unique] = sorted_sp[j];
            } else if (sorted_sp[j] != sorted_sp[j - 1]) {
                n_unique += 1;
                temp[n_unique] = sorted_sp[j];
            }
        }
        array[n_unique] int unique_sp = head(temp, n_unique); // unique neighboring species for i


        //baphy[i]=0;
        //for (t in 1:N[i]) {
            //baphy[i] += bn[t] * pow(fmax(corrn[t], 1e-2), k);
        //}

        competition[i]=0;
        for (t in 1:n_unique) {
            int sp = unique_sp[t];
            real corr1 = corr[tree_sp[focal_idx[i]],sp];
            real ra_sum = 0;
            for (h in 1:len) {
                if (nei_sp[h]== sp) {
                    ra_sum += pow(nei_ra[h],eta);
            }
            real ra_ratio = ra_sum*pow(corr1/corr0,k)/(N0*pow(r0,eta));
            competition[i] += log(ra_ratio);
            }

        }
        //competition[i]=beta[tree_sp[i]]*(baphy[i]-BA_compet0);//*
        avails[i]=(log(ra[i])-log(r0))*r[tree_sp[i]];
        mu[i]=log(y0[tree_sp[i]]) + avails[i]-competition[i];
    }
}

model{
    sigma ~ normal(0, 0.095 / 2.57);
    //y0 ~ normal(0,10/2.57);
    // y0_mu ~ normal(0,9/2.57);
    // y0_tau ~ normal(0,2/2.57);

    log_y0_mu ~ normal(0.9,0.4);
    log_y0_tau ~ normal(0,0.4);
    y0_raw ~ std_normal();

    log_beta_mu ~ normal(-3.8,log(1.8));
    log_beta_tau ~normal(0,log(1.3)); 
    beta_raw ~ std_normal();// ** these priors make sense? 

    logodds_r_mu ~ normal(0.67,0.9);
    logodds_r_tau ~ normal(0,0.1);
    logodds_r_raw ~ std_normal();

    // r_mu ~ beta(8,4);
    // r_phi ~ normal(13,2) T[0,];
    
    //  for (i in 1:S) {
    //      //y0[i]~normal(y0_mu,y0_tau) T[0,];
    // //     beta[i]~normal(beta_mu,beta_tau) T[0,];
    //      //r[i]~beta(r_mu*r_phi,(1-r_mu)*r_phi);
    //  }

    k ~ beta(2,2);
    //r ~ beta(4,2);
    // regard 1000 cm^2 as 1 unit of BA
    //beta ~ normal(0,log(1.1)/2.57);
    for (i in 1:Nf) {
        log(y[i]) ~ normal(mu[i],sigma);
    }
}

generated quantities {
    array[Nf] real y_rep;
    for (i in 1:Nf) {
        y_rep[i] = lognormal_rng(mu[i],sigma);
    }
}

