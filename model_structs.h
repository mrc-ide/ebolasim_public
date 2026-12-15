typedef struct PERSON {
  int pcell,mcell;
  int listpos,infector,hh;
  unsigned short int age;
  unsigned short int to_die,Travelling,hospitalised,detected,etu; //added hospitalisation flag: ggilani 28/10/2014, added flag to determined whether this person's infection is detected or not
  unsigned short int detect_time; //added a parameter to store the day on which a case is detected, to determine whether or not they are eligible for contact tracing or not : ggilani 23/06/2015
  int contactTraced,dayDetected; //added a parameter to store whether someone is contact traced or not: ggilani 06/06/17
  int vaccRing,ringCase; //added to track who is in the third ring of vaccination and which ring they are associated with: ggilani 29/05/19
  int hosp_AU; //added identifier for which admin unit a host is hospitalised in: ggilani 24/11/14
  unsigned short int nc_plus_hh_disabled,esocdist_comply,quar_start_time,quar_comply,isolation_start_time,isolation_stop_time,keyworker,hcw,flw; //added isolation stop time to help with contact tracing. Also added hcw and flw flags
  unsigned short int absent_start_time,absent_stop_time;
  unsigned short int safeBurial;
  unsigned short int PlaceGroupLinks[NUM_PLACE_TYPES];
  int PlaceLinks[NUM_PLACE_TYPES];
  int PlacePresence[NUM_PLACE_TYPES]; //added this to help keep track of household members who should be in similar places, when actually doing the place assignment: ggilani 10/02/17
  float base_inf_level;
  float infectiousness,susc,vacc_eff,infectiousMult; //added infectiousMult to help reset infectiousness
  double rep_rate,vacc_accept,hcs_accept; // added this to allow for clustering of reporting rates in households/places: ggilani 
  short int inf,infect_type;
  unsigned short int infection_time,latent_time,symptom_time,recovery_time,hospital_time; //added time to hospitalisation: ggilani 28/10/2014
  unsigned short int treat_start_time,treat_stop_time,contactTraced_start_time,contactTraced_end_time; //added contact tracing start time as well: ggilani 14/06/17
  unsigned short int num_treats,resist;
  int vacc_start_time; //switched to int so we can vaccinate before the outbreak
  int revacc; //added this to check which HCWs are being revaccinated
} person;  

typedef struct HOUSEHOLD {
  int FirstPerson;
  unsigned short int nh;
  float loc_x,loc_y;
  unsigned short int nhr,stockpile;
  float income;
  int ce; //added this for a RCCE-like intervention to modify healthcare seeking behaviour - ggilani 08/09/2026
} household;


typedef struct POPVAR {
  int NL,S,L,I,R,D,cumI,cumR,cumD,cumC,cumTC,cumFC,cumInf_h,cumInf_n,cumInf_s,cumDC,trigDC,cumFI,cumSDB,cumDD; //added cumFI to account for cumulative funeral transmissions: ggilani 24/10/14
  int ETU,cumETU,cumH; //Added total and cumulative hospitalisation: ggilani 28/10/14
  int CT,cumCT,CC,cumCC; //Added total and cumulative contact tracing: ggilani 15/06/17
  int cumC_country[MAX_COUNTRIES]; //added cumulative cases by country: ggilani 12/11/14
  int cumHQ,cumAC,cumAA,cumAH,cumACS,cumAPC,cumAPA,cumAPCS;
  int Na[NUM_AGE_GROUPS],cumIa[NUM_AGE_GROUPS],cumCa[NUM_AGE_GROUPS],cumDa[NUM_AGE_GROUPS],cumDCa[NUM_AGE_GROUPS],cumETUa[NUM_AGE_GROUPS], cumHa[NUM_AGE_GROUPS],cumVa[NUM_AGE_GROUPS], cumVGa[NUM_AGE_GROUPS]; //added detected cases, hosp and vacc by age group - ggilani 22/02/22
  int cumI_adunit[MAX_ADUNITS],cumC_adunit[MAX_ADUNITS],cumT_adunit[MAX_ADUNITS],cumETU_adunit[MAX_ADUNITS], disETU_adunit[MAX_ADUNITS],ETU_adunit[MAX_ADUNITS], cumH_adunit[MAX_ADUNITS], H_adunit[MAX_ADUNITS], cumDC_adunit[MAX_ADUNITS], cumD_adunit[MAX_ADUNITS],cumDD_adunit[MAX_ADUNITS], cumDR_adunit[MAX_ADUNITS]; //added cumulative hospitalisation per admin unit: ggilani 28/10/14, cumulative detected cases per adunit: ggilani 03/02/15
  int cumCT_adunit[MAX_ADUNITS],CT_adunit[MAX_ADUNITS],cumV_adunit[MAX_ADUNITS],cumVG_adunit[MAX_ADUNITS],cumCC_adunit[MAX_ADUNITS],CC_adunit[MAX_ADUNITS],cumSDB_adunit[MAX_ADUNITS]; //added cumulative and CT per admin unit: ggilani 15/06/17
  int capETU_adunit[MAX_ADUNITS]; //added something to store whether hospitals are over capacity in each adunit: ggilani 04/05/22
  int cumItype[INFECT_TYPE_MASK],cumI_keyworker[2],cumC_keyworker[2],cumT_keyworker[2],cumD_keyworker[2],cumDet_route[4];
  int cumI_resist[MAX_NUM_RESIST_TYPES],cumC_resist[MAX_NUM_RESIST_TYPES],cumT_resist[MAX_NUM_RESIST_TYPES];
  int *inv_cell_inf,*inf_queue[MAX_NUM_THREADS],n_queue[MAX_NUM_THREADS*CACHE_LINE_SIZE];
  int *p_queue[NUM_PLACE_TYPES],*pg_queue[NUM_PLACE_TYPES],np_queue[NUM_PLACE_TYPES];
  int NumPlacesClosed[NUM_PLACE_TYPES],n_mvacc,mvacc_cum;
  int NumBeds,NumBeds_adunits[MAX_ADUNITS];
  float *cell_inf;
  double sumRad2,maxRad2,cumT,cumV,cumVG,cumUT,cumTP,cumV_daily,cumVG_daily,cumVI; //added cumVG, cumVG_daily
  int *CellMemberArray,*CellSuscMemberArray;
  int **InvAgeDist; 
  int *mvacc_queue;
  //added for radiation model
  int *MobilityLinks, *InvCDFArray;
  float *MobilityProbs;
  long long NumMobilityLinks;
  int vaccdose_dist[NUM_VACCDOSE_GROUPS], vaccdosecell_dist[NUM_VACCDOSECELL_GROUPS], vaccdosering_dist[NUM_VACCDOSECELL_GROUPS], vaccdistance_dist[NUM_VACCDIST_GROUPS], vaccpop_dist[NUM_POP_GROUPS]; //added this to output dose per case and radius distribution for geo vaccination
  int *h_queue[MAX_ADUNITS],nh_queue[MAX_ADUNITS],*hd_queue[MAX_ADUNITS],nhd_queue[MAX_ADUNITS]; //queues for hospitalisation: ggilani 30/10/14
  int *ct_queue[MAX_ADUNITS],nct_queue[MAX_ADUNITS]; // queues for contact tracing: ggilani 12/06/17
  int* sdb_queue[MAX_ADUNITS], nsdb_queue[MAX_ADUNITS]; // queues for safe and dignified burials: ggilani 08/10/26
  int *vacc_queue, *ringvacc_queue, *ring_queue, *geovacc_queue, nvacc_queue,nringvacc_queue, ngeovacc_queue, ringvacc_cum, ringvacc_ind, geovacc_cum, geovacc_ind, vacc_ind, vacc_cum, *ringvacclist, *ringlist; //queues for vaccine: ggilani 20/08/19
  double *origin_dest[MAX_ADUNITS]; //added intermediate storage for calculation of origin-destination matrix: ggilani 02/02/15
  int dum[CACHE_LINE_SIZE];
} popvar;

typedef struct RESULTS {
  double t,S,L,I,R,D,incC,incTC,incFC,incL,incI,incR,incD,incFI,incDC,incDD,incSDB,incVI; //added incFI to monitor incidence of infections from funeral transmission: ggilani 24/10/14, added incidence of detected cases: 08/03/2017
  double ETU,incETU,incH; //added total hospitalisation and incidence of hospitalisation: ggilani 28/10/14
  double CT,incCT,CC,incCC; //added total numbers being contact traced and incidence of contact tracing: ggilani 15/06/17
  double nBeds; //number of beds available on any given day: ggilani 12/04/22
  double incC_country[MAX_COUNTRIES]; //added incidence of cases
  double cumT,cumUT,cumTP,cumV,capV,cumTmax,cumVmax,cumDC,cumDD,cumSDB,extinct,detected,cumVG,capVG; //added cumVG. added detected: ggilani 13/09/23
  double incHQ,incAC,incAH,incAA,incACS,incAPC,incAPA,incAPCS;
  double incIa[NUM_AGE_GROUPS],incCa[NUM_AGE_GROUPS],incDa[NUM_AGE_GROUPS],incDCa[NUM_AGE_GROUPS],incETUa[NUM_AGE_GROUPS], incHa[NUM_AGE_GROUPS], incVa[NUM_AGE_GROUPS];
  double incItype[INFECT_TYPE_MASK],Rtype[INFECT_TYPE_MASK],Rage[NUM_AGE_GROUPS],Rdenom;
  double rmsRad,maxRad,PropPlacesClosed[NUM_PLACE_TYPES];
  double incI_adunit[MAX_ADUNITS], incC_adunit[MAX_ADUNITS],incETU_adunit[MAX_ADUNITS], ETU_adunit[MAX_ADUNITS], disETU_adunit[MAX_ADUNITS], incDC_adunit[MAX_ADUNITS];// , cumT_adunit[MAX_ADUNITS], incH_adunit[MAX_ADUNITS], H_adunit[MAX_ADUNITS], incDC_adunit[MAX_ADUNITS]; //added incidence of hospitalisation per day: ggilani 28/10/14, incidence of detected cases per adunit,: ggilani 03/02/15
  double incCT_adunit[MAX_ADUNITS], CT_adunit[MAX_ADUNITS], incV_adunit[MAX_ADUNITS], incVG_adunit[MAX_ADUNITS], incSDB_adunit[MAX_ADUNITS];
  //double incCC_adunit[MAX_ADUNITS], CC_adunit[MAX_ADUNITS],incV_adunit[MAX_ADUNITS],incVG_adunit[MAX_ADUNITS]; //added incidence of contact tracing and number of people being contact traced per admin unit: ggilani 15/06/17
  //double incD_adunit[MAX_ADUNITS],incDD_adunit[MAX_ADUNITS], incDR_adunit[MAX_ADUNITS]; //added detected deaths, detected recoveries, safe burials per adunit, beds per admin unit
  double capETU_adunit[MAX_ADUNITS],capSDB_adunit[MAX_ADUNITS],capCT_adunit[MAX_ADUNITS],nBeds_adunit[MAX_ADUNITS]; //added marker for hospital capacity in each admin unit: ggilani 04/05/22
  double incI_keyworker[2],incC_keyworker[2],cumT_keyworker[2],incD_keyworker[2],incDet_route[4];
  double incI_resist[MAX_NUM_RESIST_TYPES],incC_resist[MAX_NUM_RESIST_TYPES],cumT_resist[MAX_NUM_RESIST_TYPES];
  float *bmi2,*bmi3,*bmi4;
} results ;

// Added Events struct to allow us to log and write out infection events: ggilani 10/10/14
typedef struct EVENTS {
	double infectee_x, infectee_y, t ,infector_x, infector_y;
	int run, infectee_ind, infector_ind, infectee_adunit, infector_adunit, listpos,infectee_cell,infector_cell,infectee_cell_n,infector_cell_n,thread, same_hh, infectee_hcw, infector_hcw, age, to_die, contact, safe_burial, detected;
	double infection_time, latent_time, recovery_time, hospital_time, etu_time, detection_time, t_infector;
	int same_place[NUM_PLACE_TYPES];
} events;

/*
  HQ - quarantined households
  AH - Quarantined (and perhaps sick) working adults
  AC - Non-quarantined working adult cases absent thru sickness.
  AA - Absent working adults who are caring for sick children (only assigned if no non-working, quarantine or sick adults available).  
  ACS - Children below care requirement cut-off age who are absent (sick or quarantined)

  APC - Non-quarantined working adult cases absent due to closure of their workplace (excl teachers).
  APA - Absent working adults who are caring for children at home due to school closure (only assigned if no non-working, quarantine or sick adults available).  
  ACS - Children below care requirement cut-off age who are absent due to school closure


  AH x rq + AC + AA +(APC+APA) x rc = total adult absence
  rq=ratio of quarantine time to duration of absence due to illness 
  rc=ratio of school/workplace closure duration of absence due to illness
*/

typedef struct INDEXLIST {
  int id;
  float prob;
} indexlist;

typedef struct AIRPORT {
  int num_mcell,num_place,Inv_prop_traffic[129],Inv_DestMcells[1025],Inv_DestPlaces[1025];
  unsigned short int country,adunit,num_connected,control,*conn_airports;
  float int_traffic,total_traffic,loc_x,loc_y,control_start_time,control_end_time;
  float *prop_traffic;  
  indexlist *DestMcells,*DestPlaces;
} airport;

typedef struct MICROCELL {
  /* Note use of short int here limits max run time to USHRT_MAX*TimeStep - e.g. 65536*0.25=16384 days=44 yrs.
     Global search and replace of 'unsigned short int' with 'int' would remove this limit, but use more memory.
  */
  int n,adunit,nh,FirstHousehold; //added number of households for geo vaccine sampling
  int *members;
  unsigned short int country;

  int *places[NUM_PLACE_TYPES];
  unsigned short int np[NUM_PLACE_TYPES];
  unsigned short int moverest,placeclose,socdist,keyworkerproph,move_trig,place_trig,socdist_trig,keyworkerproph_trig;
  unsigned short int move_start_time,move_end_time;
  unsigned short int place_end_time,socdist_end_time,keyworkerproph_end_time;
  unsigned short int treat,vacc,treat_trig,vacc_trig;
  unsigned short int treat_start_time,treat_end_time;
  unsigned short int vacc_start_time;
  unsigned short int comm_eng, ce_trig, ce_start_time;
  
  int ntriggervacc, totalvacc, minvaccdist_dose, maxvaccdist_dose,popvacc;
  double minvaccdist, maxvaccdist, minvaccdist_t,maxvaccdist_t;

  indexlist *AirportList;
  float tot_traffic;
  //for road network
  int road_connection;
} microcell;

typedef struct CELL {
  int n,S,L,I,R,D,cumTC,S0,tot_treat,tot_vacc;
  int *members,*susceptible,*latent,*infected;
  int *InvCDF;
  float tot_prob, *cum_trans,*max_trans;
  short int CurInterv[MAX_INTERVENTION_TYPES];
  //for radiation model
  //int nn,*NeighboursIndexRad,*InvCDFLookupRad;
  //float TotProbRad,*CumProbRad;
  //for roads
  int road_connection, n_friction; //add n_friction to count the number of microcells contributing to overall friction for that cell
  double road_access, friction; // added friction value to cell: ggilani 17/07/26
  //for capital city only effect
  int capital_city;
} cell;

typedef struct PLACE {
  int n,mcell,n_current,maxcapacity,nhcws,nflws;
  unsigned short int ng,treat,control_trig,country;
  unsigned short int close_start_time,close_end_time,treat_end_time;
  unsigned short int *AvailByAge;
#ifdef ABSENTEEISM_PLACE_CLOSURE
  unsigned short int Absent[MAX_ABSENT_TIME],AbsentLastUpdateTime;
#endif
  float loc_x,loc_y;
  int* group_start, * group_size, * members, *flwmembers;
} place;

typedef struct INTERVENTION {
	int InterventionType,DoAUThresh,NoStartAfterMin;
	double StartTime,StopTime,MinDuration,RepeatInterval,TimeOffset;
	double StartThresholdHigh,StartThresholdLow,StopThreshold,Level,LevelCellVar,LevelAUVar,LevelCountryVar,ControlParam,LevelClustering;
	unsigned int MaxRounds,MaxResource;
	} intervention;

typedef struct ADMINUNIT {
  int id,cnt_id,NI,NIactive[MAX_INTERVENTION_TYPES],n,revacc; //added n - number of people in admin unit: ggilani 05/01/15
  int ActiveInterv[MAX_INTERVENTION_TYPES][MAX_INTERVENTIONS_PER_ADUNIT];
  intervention InterventionList[MAX_INTERVENTIONS_PER_ADUNIT];
  char cnt_name[100],ad_name[200];
  int NP,place_close_trig;
  int currentETUBeds,totalETUBeds,nextETUBeds,initialETUBeds;
  int flagETUBeds,ETUbedsActive; //added flag to count the number of times to increment beds: ggilani 30/03/17
  double timeETUBedsAvailable; //bed capacity parameters per admin unit and operation time: ggilani 28/10/14
  double nextTimeToETUBeds; //

  double propETUBeds_inAU; //proportion of beds for use by patients inside the admin unit: ggilani 24/11/14
  int *h_queue,nh_queue; //queues for hospitalisation: ggilani 30/10/14
  int caseDetPreFuneralControl;
  double delayDetFuneralControl,initPropSafeFunerals,secPropSafeFunerals,initRelInfSafeFuneral,secRelInfSafeFuneral; //admin unit level funeral controls: ggilani 10/11/14
  double timeToSafeFuneral, startFuneralControl, endFuneralControl, nextTimeToSDB, lastCaseDay; //admin unit level funeral controls: ggilani 10/11/14
  int contactTraceCapacity,contactTraceCapacityInc, contactTraceCaseThreshold,contactTraceCurrent,nextTimeToCT,maxSDB,nextSDB,currentSDB, SDBActive; //number of cases that can be successfully contact traced per admin unit: ggilani 13/11/14
  int contactTraceStartDay, contactTraceThresholdCrossed; //day on which contact tracing starts for an admin unit and whether threshold has been crossed yet or not: ggilani 23/06/15
  int *ct_queue,nct_queue,*ct,nct,*sdb_queue,nsdb_queue; //queues for admin unit based contact tracing: ggilani 12/06/17 - including arrays to store people who are actually being contact traced as well as those in the queue for contact tracing
  double *origin_dest; //storage for origin-destination matrix between admin units: ggilani 28/01/15, 
  double **place_net; //storage for place networks: gnedjati 25/06/26
  double place_dist[NUM_PLACE_TYPES], min_place_dist[NUM_PLACE_TYPES], max_place_dist[NUM_PLACE_TYPES];
  double caseDetectRate; //case detection rate: ggilani 03/02/15
  double caseDetectInit;
} adminunit;

typedef struct PARAM {
  int DoBin,DoSaveSnapshot,DoLoadSnapshot,DoTimeSeries;
  double SnapshotSaveTime,SnapshotLoadTime;
  int N,NH,NR,NRN,NRactual,NRactE,NRactNE,UpdatesPerSample,NumSamples,KernelType,MoveKernelType,AirportKernelType;
  unsigned int BinFileLen;
  int NC,NMC,NMCL,NCP,NMCP,ncw,nch,nmcw,nmch,DoUTM_coords,nsp,DoSIS,DoInitEquilib,DoSeasonality;
  int DoAdUnits,NumAdunits,DoAdunitBoundaries,AdunitLevel1Divisor,AdunitLevel1Mask,AdunitBitmapDivisor,CountryDivisor;
  int DoAdunitBoundaryOutput,DoAdunitDemog,DoCorrectAdunitPop,DoSpecifyPop,DoAdunitIncome,AdunitLevel1Lookup[ADUNIT_LOOKUP_SIZE];
  int DoOutputPlaceDistForOneAdunit,OutputPlaceDistAdunit,OutputDensFile;
  int DoOneGen,OutputAll,BitmapMovieFrame,MaxCorrSample,DoLatent,InfQueuePeakLength,NumThreads,MaxNumThreads,DoDetectDelay;
  int bwidth,bheight,bheight2,bminx,bminy,OutputBitmap,DoSI,DoHeteroDensity,DoPeriodicBoundaries,DoImmuneBitmap,OutputBitmapDetected; //added OutputBitmapDetected - ggilani 04/08/15
  int DoHouseholds, DoPlaces, PlaceTypeNum, Nplace[NUM_PLACE_TYPES], SmallEpidemicCases, DoPlaceGroupTreat, OutbreakDetected, DayOutbreakDetected; //added OutbreakDetected -ggilani 13/09/23
  int NumInitialInfections[MAX_NUM_SEED_LOCATIONS],DoRandomInitialInfectionLoc,DoAllInitialInfectioninSameLoc;
  int MinPopDensForInitialInfection,NumSeedLocations, MaxPopDensForInitialInfection,InitialInfectionsAdminUnit[MAX_NUM_SEED_LOCATIONS];
  int DoAge,DoSymptoms,LoadSaveNetwork,TargetCountry,RestrictTreatToTarget,IncThreshPop,GlobalIncThreshPop,TargetCountry2,TargetCountry3;
  int OutputNonExtinct,DoInfectiousnessProfile,DoInfectionTree,DoWholeHouseholdImmunity,DoSpatial,DoDeath,UpdatesPerDemogUpdate;
  int DoAirports,Nairports,Air_popscale,DoSchoolFile,DoRealSymptWithdrawal,CaseAbsentChildAgeCutoff,DoEarlyCaseDiagnosis,DoInterventionFile;
  long seed1,seed2,seed3,seed4;
  int ResetSeeds,DoFixedSeeds; //added this to reset seeds for each run - ggilani 09/03/17, and added FixedSeeds to allow for us to input a set of seeds - ggilani 08/03/2023
  long FixedSeeds[MAX_FIXED_SEEDS][2]; //added this to store fixed seeds for each run - ggilani 08/03/2023
  long newseed1,newseed2,newseed3,newseed4; //added these to allow for seeds to be reset - ggilani 09/03/17
  int KeepSameSeeds, ResetSeedsPostIntervention, ResetSeedsFlag;
  int TimeToResetSeeds;
  double SpatialBoundingBox[4],LocationInitialInfection[MAX_NUM_SEED_LOCATIONS][2],TimeStepsPerDay,TimeStepsPerYear;
  double FalsePositiveRate,FalsePositivePerCapitaIncidence, FalsePositiveAgeRate[NUM_AGE_GROUPS];
  double latent_icdf[CDF_RES+1],infectious_icdf[CDF_RES+1],infectious_prof[INFPROF_RES+1],infectiousness[MAX_INFECTIOUS_STEPS],detect_icdf[CDF_RES+1];
  double T,TimeStep, SampleTime, SampleStep,BitmapAspectScale;
  int ts_age,TimeStepsPerDayInt;
  double scalex,scaley,width,height,cwidth,cheight,mcwidth,mcheight;
  double KernelShape,KernelScale,KernelP3,KernelP4,KernelDelta,MoveKernelShape,MoveKernelScale,MoveKernelP3,MoveKernelP4;
  double AirportKernelShape,AirportKernelScale,AirportKernelP3,AirportKernelP4,AirportTrafficScale,CellPop2;
  double R0,R0scale,ContactsPerDay, LocalBeta, LatentPeriod,InfectiousPeriod,R0household,R0places,R0spatial;
  double Seasonality[DAYS_PER_YEAR];
  double InfectiousnessSD,R0DensityScalePower,InfectiousnessGamA,InfectiousnessGamR,SuscReductionFactorPerInfection,InfectiousnessBetaA,InfectiousnessBetaB;
  double LethalInfectiousPeriod, ProportionSymptomatic[NUM_AGE_GROUPS],LatentToSymptDelay,SymptInfectiousness;
  double SymptSpatialContactRate,SymptPlaceTypeContactRate[NUM_PLACE_TYPES],InhibitInterAdunitPlaceAssignment[NUM_PLACE_TYPES];
  double SymptPlaceTypeWithdrawalProp[NUM_PLACE_TYPES],CaseAbsenteeismDuration,CaseAbsenteeismDelay;
  double CaseAbsentChildPropAdultCarers;
  double RelativeTravelRate[NUM_AGE_GROUPS],RelativeSpatialContact[NUM_AGE_GROUPS];
  double AgeSusceptibility[NUM_AGE_GROUPS],AgeInfectiousness[NUM_AGE_GROUPS],InitialImmunity[NUM_AGE_GROUPS];
  double WAIFW_Matrix[NUM_AGE_GROUPS][NUM_AGE_GROUPS];
  double HotelPropLocal,JourneyDurationDistrib[MAX_TRAVEL_TIME],LocalJourneyDurationDistrib[MAX_TRAVEL_TIME];
  double MeanJourneyTime,MeanLocalJourneyTime;
  int InvJourneyDurationDistrib[1025],InvLocalJourneyDurationDistrib[1025];
  double HouseholdTrans,HouseholdSizeDistrib[MAX_ADUNITS][MAX_HOUSEHOLD_SIZE],HouseholdTransPow;
  double HouseholdDenomLookup[MAX_HOUSEHOLD_SIZE];
  double EvolInfectMax,EvolInfectStep,EvolInfectMutationRate;
  int EvolResistNumTypes;
  double EvolResistTreatMutationRate,EvolResistProphMutationRate,EvolResistRelProphSusc[MAX_NUM_RESIST_TYPES],EvolResistRelTreatDeathDrop[MAX_NUM_RESIST_TYPES];
  double EvolResistRelInf[MAX_NUM_RESIST_TYPES],EvolResistRelTreatInfDrop[MAX_NUM_RESIST_TYPES],EvolResistRelTreatSympDrop[MAX_NUM_RESIST_TYPES];
  double EvolResistSeedProp[MAX_NUM_RESIST_TYPES];
  int PlaceTypeAgeMin[NUM_PLACE_TYPES],PlaceTypeAgeMax[NUM_PLACE_TYPES],PlaceTypeMaxAgeRead[NUM_PLACE_TYPES];
  int PlaceTypeAgeMin2[NUM_PLACE_TYPES],PlaceTypeAgeMax2[NUM_PLACE_TYPES];
  int PlaceTypeAgeMin3[NUM_PLACE_TYPES],PlaceTypeAgeMax3[NUM_PLACE_TYPES];
  int PlaceTypeNearestNeighb[NUM_PLACE_TYPES],PlaceTypeDoHousehold[NUM_PLACE_TYPES],PlaceTypeKernelType[NUM_PLACE_TYPES];
  double PlaceTypePropAgeGroup[NUM_PLACE_TYPES],PlaceTypePropAgeGroup2[NUM_PLACE_TYPES];
  double PlaceTypePropAgeGroup3[NUM_PLACE_TYPES],PlaceTypeKernelShape[NUM_PLACE_TYPES],PlaceTypeKernelScale[NUM_PLACE_TYPES];
  double PlaceTypeKernelP3[NUM_PLACE_TYPES],PlaceTypeKernelP4[NUM_PLACE_TYPES],PlaceTypeTrans[NUM_PLACE_TYPES];
  double PlaceTypeMeanSize[NUM_PLACE_TYPES],PlaceTypePropBetweenGroupLinks[NUM_PLACE_TYPES],PlaceTypeSizeSD[NUM_PLACE_TYPES]; //added PlaceTypeSizeSD for lognormal distribution - ggilani 09/02/17
  double PlaceTypeSizePower[NUM_PLACE_TYPES],PlaceTypeSizeOffset[NUM_PLACE_TYPES],PlaceTypeSizeMax[NUM_PLACE_TYPES];
  int PlaceHouseholdOverlap; //added this to allow to specify when/if household members should be assigned to overlapping places - ggilani 10/02/17
  double PlaceHouseholdDivisor; //added this to allow us to specify how to divide household members between places - ggilani 22/02/22
  double PlaceTypeGroupSizeParam1[NUM_PLACE_TYPES],PlaceExclusivityMatrix[NUM_PLACE_TYPES*NUM_PLACE_TYPES]; //changed PlaceExclusivityMatrix from [NUM_PLACE_TYPES][NUM_PLACE_TYPES]
  double PropAgeGroup[MAX_ADUNITS][NUM_AGE_GROUPS],PopByAdunit[MAX_ADUNITS][2],MedianIncomeByAdunit[MAX_ADUNITS],MeanAnnualDeathRate;
  double MortalityByAge[MAX_ADUNITS][NUM_AGE_GROUPS*AGE_GROUP_WIDTH],CumulPropDead[MAX_ADUNITS][NUM_AGE_GROUPS*AGE_GROUP_WIDTH+1],InvLifeExpecDist[MAX_ADUNITS][1001];
  int HouseholdsByAdunit[MAX_ADUNITS],PrivateStockByAdunit[MAX_ADUNITS];
  double IncomeWeibullPower,MedianIncome;
  double PlaceCloseTimeStart,PlaceCloseTimeStart2,PlaceCloseDurationBase,PlaceCloseDuration,PlaceCloseDuration2,PlaceCloseDelayMean,PlaceCloseRadius,PlaceCloseRadius2;
  double GeoVaccTimeStart, FuneralControlTimeStart, ContactTracingTimeStart, RingVaccTimeStart, ETUTimeStart; //added more start times
  double PlaceCloseEffect[NUM_PLACE_TYPES],PlaceCloseSpatialRelContact,PlaceCloseHouseholdRelContact;
  double PlaceCloseCasePropThresh,PlaceCloseAdunitPropThresh,PlaceCloseFracIncTrig;
  double ColourPeriod,BoundingBox[4],BitmapScale,BitmapStartTime,BitmapStopTime;
  double TreatSuscDrop,TreatInfDrop,TreatDeathDrop,TreatSympDrop,TreatDelayMean,TreatTimeStart,TreatPlaceGeogDuration;
  double TreatProphCourseLength,TreatCaseCourseLength,TreatPropRadial,TreatRadius,TreatRadius2,TreatCellIncThresh;
  double TreatPropCases,TreatPropCaseHouseholds,TreatHouseholdsDuration;
  double PrivateTreatDelayMean,PrivateTreatPropCaseHouseholds,PrivateTreatPropCases;
  double TreatPlaceProbCaseId[NUM_PLACE_TYPES],TreatPlaceTotalProp[NUM_PLACE_TYPES];
  double TreatMaxCoursesBase,TreatNewCoursesRate,TreatNewCoursesStartTime,TreatMaxCourses,PropPrivateStockpile;
  double VaccSuscDrop,VaccSuscDrop2,HCWVaccSuscDrop,VaccInfDrop,VaccMortDrop,VaccSympDrop,VaccDelayMean,VaccTimeStart,VaccTimeEfficacySwitch,VaccTimeStartGeo, TimeVaccIncDosePerDay, TimeIncVaccTeams;
  double VaccTimeToEfficacy,VaccProp,VaccRadius,VaccRadius2,VaccMinRadius,VaccMinRadius2,VaccPropCaseHouseholds,VaccHouseholdsDuration,VaccMaxCoursesBase,VaccRadiusHighDensity,VaccRadiusHighDensity2;
  int DoVaccDailyReplenishment, DoVaccBulkReplenishment, QueueIncVaccDose;
  double VaccNewCoursesRate,VaccNewCoursesBulk,VaccNewCoursesStartTime,VaccNewCoursesDelay,VaccNewCoursesStartTimeBase, VaccNewCoursesBoostStartTimeBase, VaccNewCoursesInitFracBulk, VaccNewCoursesInitBulk, VaccNewCoursesInitDelay, VaccNewCoursesBoostStartTime, VaccMaxCourses,VaccNewCoursesEndTime,VaccEfficacyDecay,VaccCellIncThresh,VaccCampaignInterval,VaccCoverageIncreasePeriod;
  double GeoVaccCellIncThresh, FuneralControlCellIncThresh, ContactTracingCellIncThresh, RingVaccCellIncThresh, ETUCellIncThresh; //added more thresholds for interventions
  double VaccTimeToEfficacyThirdVaccRing;
  int RevaccHCWs,DoRingVaccination, NVaccRings, NVaccRingsActive, MinVaccAge, VaccDosePerDay, VaccGeoDosePerDay, MaxVaccDosePerDay, MaxVaccGeoDosePerDay, BaseVaccDosePerDay, BaseVaccGeoDosePerDay, VaccDoseFlag, UpdateVaccDosePerDay, VaccDosesPerCasePerCell; //added this for ring vaccination - ggilani 15/02/2017
  int ResetVaccQueue; //added to reset vaccination queue daily - ggilani 19/12/23
  int DoGeoVaccination,OnlyDoGeoVaccWhenNoRing;
  double initProbEstablishRing, ProbEstablishRing, ProbEstablishRingScale;
  int DoClusterVaccAccept, DoClusterHCS;
  int NPropRingVacc, CurrIndPropRingVacc; //added for updated ring vaccination code - gilani 29/05/19
  double PropRingVacc,TimeToIncVaccRing; //added this for ring vaccination - ggilani 15/02/2017
  double ChangePointPropRingVacc[MAX_CHANGE_POINTS], ListPropRingVacc[MAX_CHANGE_POINTS]; //added this for ring vaccination - ggilani 29/05/19
  int VaccRingScale, VaccCaseScale; //added to control vaccination from commandline
  double VaccPropScale,VaccDelayScale,VaccEffTimeScale,initVaccProp,VaccPropChange; //added to control vaccination from commandline
  int LimitGeoVaccDosesPerCase,StopVaccinationPostThreshold,PopHighDensityCell; //to stop triggering vaccination in cells once vaccination acceptance threshold is reached
  double PreAlertControlPropCasesId, PostAlertControlPropCasesId,ControlPropCasesId;
  double MoveRestrRadius,MoveRestrRadius2;
  double MoveDelayMean,MoveRestrEffect,MoveRestrDuration,MoveRestrTimeStart;
  double AirportCloseTimeStart,AirportCloseDuration,AirportCloseEffectiveness;
  double CaseIsolationTimeStart,CaseIsolationDuration,CaseIsolationEffectiveness,CaseIsolationHouseEffectiveness;
  double CaseIsolationDelay,CaseIsolationPolicyDuration,CaseIsolationProp;
  double HQuarantineTimeStart,HQuarantineHouseDelay,HQuarantineHouseDuration,HQuarantinePolicyDuration,HQuarantinePropIndivCompliant;
  double HQuarantinePropHouseCompliant,HQuarantinePlaceEffect[NUM_PLACE_TYPES],HQuarantineSpatialEffect,HQuarantineHouseEffect;
  double SocDistTimeStart,SocDistDuration,SocDistHouseholdEffect,SocDistPlaceEffect[NUM_PLACE_TYPES],SocDistSpatialEffect;
  double ESocDistHouseholdEffect,ESocDistPlaceEffect[NUM_PLACE_TYPES],ESocDistSpatialEffect,ESocProportionCompliant;
  double SocDistRadius,SocDistRadius2;
  double KeyWorkerProphTimeStart,KeyWorkerProphDuration,KeyWorkerPropInKeyPlaces[NUM_PLACE_TYPES],KeyWorkerHouseProp;
  double KeyWorkerProphRenewalDuration,KeyWorkerProphRadius,KeyWorkerProphRadius2;
  double TreatTimeStartBase,VaccTimeStartBase,MoveRestrTimeStartBase,PlaceCloseTimeStartBase,PlaceCloseTimeStartBase2,GeoVaccTimeStartBase,ETUTimeStartBase; //added GeoVaccTimeStartBase and HospTimeStartBase - ggilani 13/09/23
  double AirportCloseTimeStartBase,HQuarantineTimeStartBase,CaseIsolationTimeStartBase,SocDistTimeStartBase,KeyWorkerProphTimeStartBase,ContactTracingTimeStartBase,RingVaccTimeStartBase,FuneralControlTimeStartBase; //added contact tracing, ring vacc and funeralcontrol base start time
  double InfectionImportRate1,InfectionImportRate2,InfectionImportChangeTime,ImportInfectionTimeProfile[MAX_DUR_IMPORT_PROFILE];
  int PreControlClusterIdCaseThreshold,DoPerCapitaTriggers,DoGlobalTriggers,MoveRestrCellIncThresh, NumUndetectedInfPreOutbreakAlert;
  int PlaceCloseCellIncThresh,TriggersSamplingInterval,PlaceCloseIndepThresh,SocDistCellIncThresh,VaccPriorityGroupAge[2];
  int PlaceCloseAdunitPlaceTypes[NUM_PLACE_TYPES],DoPlaceCloseOnceOnly,PrivateStockpileOrderByIncome;
  int VaccMaxRounds,VaccByAdminUnit,VaccAdminUnitDivisor,TreatByAdminUnit,TreatAdminUnitDivisor,MoveRestrByAdminUnit,MoveRestrAdminUnitDivisor,PlaceCloseByAdminUnit,PlaceCloseAdminUnitDivisor;
  int KeyWorkerProphCellIncThresh,KeyWorkerPopNum,KeyWorkerPlaceNum[NUM_PLACE_TYPES],KeyWorkerNum,KeyWorkerIncHouseNum;
  int MinAgeHCWFLW, MaxAgeHCWFLW; //added min and max age for HCW
  int DoBlanketMoveRestr,PlaceCloseIncTrig,TreatMaxCoursesPerCase,DoImportsViaAirports,DoMassVacc,DurImportTimeProfile;
  unsigned short int usHQuarantineHouseDuration,usVaccTimeToEfficacy,usVaccTimeEfficacySwitch,usVaccTimeToEfficacyThirdRing;
  unsigned short int usCaseIsolationDuration,usCaseIsolationDelay,usCaseAbsenteeismDuration,usCaseAbsenteeismDelay;
  double clP1, clP2, clP3, clP4, clP5, clP6, clP7, clP8, clP9,clP10,clP11,clP12,clP13,clP14,clP15; //command line parameters

  double RoutineImmunisationStartTime,RoutineImmunisationEffectiveCoverage,RoutineImmunisationMinAge,RoutineImmunisationMaxAge,RoutineCoverageNonDistrCountry;
  double SIAMinAge,SIAMaxAge,SIAStartTime,SIARepeatInterval,SIAEffectiveCoverage,SIADuration,VaccPhialLifetime;
  unsigned short int usRoutineImmunisationStartTime,usSIAStartTime,usRoutineImmunisationMaxAge,usRoutineImmunisationMinAge;
  unsigned short int usSIAMaxAge,usSIAMinAge,usSIARepeatInterval,usSIADuration;
  int DoDistributionVaccination,DistribNetCountry,SIADoAllCountries,VaccDosesPerPhial;
  //Added DoRecordInfEvents and MaxInfEvents in order to give the user a choice as to whether to output infection events as a line list: ggilani - 10/10/14
  int DoRecordInfEvents, MaxInfEvents, RecordInfEventsPerRun;
  int DoStopSimDC, MaxDetCaseStopSim, NumDaysProject, StopDay, ChangeDay, ChangeLength, ChangeDayBeds, StopTimeSet, UpdateIntervention, NumDaysPostCalChange, CheckTimeDetToCalibration, TargetTimeDetToCalib, TolTimeDetToCalib; // added this to stop simulation after a specified number of detected cases: ggilani 11/08/26
  double KernelPowerScale, KernelOffsetScale;
  int LimitNumInfections, MaxNumInfections;
  //Added parameters to incorporate time to death/recovery functions: ggilani - 22/10/14
  int DoMortality, DoMortalityByETU, DoEventMortality, DoAgeMortality;
  double ProportionHospitalised, AgeMortality[NUM_AGE_GROUPS], DiseaseMortality, DiseaseMortalityVacc, MortalityETU; 
  double RecoveryAmp,RecoveryShape,RecoveryScale,RecoveryProb[RECOVERY_RES];
  //Parameters for funeral transmission
  int DoFuneralTransmission, AdunitSDBCapacity, incCapacitySDB, MaxSDBPerDay, InitCasesToSDB;
  double FuneralTransmissionDuration,RelativeInfectiousnessFuneral,RelInfSafeFuneral,ProportionSafeFuneral,ProportionSafeFuneralInit,relPropSafeFuneralPostCal, CapacityToMoreSDB,DelayToSDB;
  //Parameters for hospitalisation/treatment centres: ggilani - 28/10/2014
  int DoHospitalisation, DoETUByAdUnit, DoReactETUBeds;
  int IncludeHospitalPlaceType, HospPlaceTypeNum, IncludeFLWs, HospCaseCapacity, DayHCWFLWVacc, DoHospInSameAdUnit;
  double HCWPerThousand, PropHCWFLWVacc, FLWPerThousand, RelSuscFLW, RelSuscPPE;
  double HospitalisationTime,hospital_icdf[CDF_RES+1],RelativeInfectiousnessETU,HospWaitingTime,HospitalisationTime_contactTrace, MinHospTimeBeforeOutcome; //added time to hospitalisation for a hospitalised case - ggilani 05/07/17
  int CurrIndMeanTimeToHosp,CurrIndETUBeds,CurrIndMeanTimeToHospCT;
  int NETUBeds,NMeanTimeToHosp, NMeanTimeToHospCT,ETUBeds[MAX_CHANGE_POINTS];
  double ChangePointMeanTimeToHosp[MAX_CHANGE_POINTS], ChangePointMeanTimeToHospCT[MAX_CHANGE_POINTS],ChangePointETUBeds[MAX_CHANGE_POINTS],MeanTimeToHosp[MAX_CHANGE_POINTS], MeanTimeToHospCT[MAX_CHANGE_POINTS];
  int InitCasesToETUBeds,InitNumETUBeds,SubNumETUBeds,MaxNumETUBeds, InitMaxNumETUBeds, IncMaxETUBeds, initIncMaxETUBeds, finalIncMaxETUBeds, TimeNextIncMaxETUBeds; // added these variable for reactive provisioning of beds: ggilani 30/03/2017, added maximum number of ETU beds total
  double InitDelayToETUBeds,SubDelayToETUBeds, StartTimeReactiveETUBeds,CapacityToMoreETUBeds; //added these variable for reactive provisioning of beds: ggilani 30/03/2017
  double PropHospSeek, PropHospSeekPreOutbreak, RelChangeHospSeekPostOutbreak, PropSeekCarePostCal; //added these to model healthcare seeking behaviour: ggilani 15/05/2024
  //Pseudo contact tracing parameters: ggilani 13/11/14
  int DoContactTracing,contactTraceCapacity,contactTraceCaseThreshold,contactTraceCaseThresholdInc,DoNewContactTracing; //added DoNewContactTracing - 06/06/17
  double RelativeInfectiousnessContactTraced,contactTraceDuration,propContactTraced,propContactTracedInit,propContactLost,propContactLostInit,CapacityToMoreCT,DelayToCT,MaxCTCapacity,relPropContactsLostPostCal, relPropContactsTracedPostCal, relInfDetCase;
  int CT_scale1, CT_scale2; //scaling factors for contact tracing capacity
  int CT_thresh1, CT_thresh2; //scaling for different contact tracing thresholds
  int CTinc_scale1, CTinc_scale2; //scaling for increased capacity
  int AdunitCTCapacity, AdunitCTCapacityInc, AdunitCTThreshold; //added to make contact tracing thresholds easier
  int GlobalContractTracingStarted,GlobalContractTracingIncreased; //flags to help with contact tracing
  double PropCrossBorderInf; //reduction in transmission probability if infector and potential infectee aren't in the same country: ggilani - 09/12/14
  double BC_scale; //scaling factor for cross border contact: to allow it to be input on the command line - ggilani 17/12/14
  //transmission dependent on total number of cases/current number of infectious
  int DoPrevDependTrans, DoPrevDepTransTotalCases, DoPrevDepTransCurrInf;
  double PrevDependTransThresh, PrevDependRelativeSusc;
  //origin destination matrix on or off
  int DoOriginDestinationMatrix, DoPlaceMatrix, DoOutputHosp; //added: ggilani 28/01/15
  //case detection parameters: 03/02/15 ggilani
  int DoCaseDetection,DoCaseDetectionAdunit,DoClusterCaseDetection;
  double ProbDetectCommunity, ProbDetectHosp, initProbDetectHosp, newPropCommDetectionPostCal, initProbDetectCommunity, relPropHospDetPostCal; //probability of detection in community and hospital
  double CaseDetectionRate;
  double RR1,RR2,RR3; //reporting rate scalings for Guinea, Liberia, Sierra Leone
  double RRAlt; //**separate reporting rate for individual admin units** - ggilani 18/06/2015
  int AltAU1, AltAU2; //**adunit codes that alternative reporting rate is used for** - ggilani 18/06/2015
  //things added for radiation model
  int DoRadiationMobility;
  double KernelRadiusMax,KernelRadiusMax2,PropWithinCellTransmission;
  //variables relevant to reading in and using road networks: ggilani 12/11/15
  int DoRoadNetwork,MaxRoadType,DoRoadDistanceEffect,DoRoadPopEffect,MaxRoadNeighbour,DoFrictionMap; //added DoFrictionMap to scale kernel
  double RoadAccessDistance,RoadAccessPop;
  //for capital city effect: ggilani - 26/02/15
  int DoCapitalCityEffect,DoCapitalCityDistanceEffect,DoCapitalCityPopEffect,DoCapitalCityAddEffect;
  int CapitalCityAdunit,CapitalCityAdunit2,CapitalCityAdunit3;
  double CapitalCityDistanceEffect,CapitalCityPopEffect,CapitalCityAddEffect;
  //relative susceptilbility of Guinea - added to scale down R0 in Guinea by making people there less susceptible: ggilani 23/06/2015
  double RelativeSusceptibilityGuinea,RelativeSusceptibilityLiberia;
  // couple of parameters to allow use to specify where a case is imported to: ggilani 01/07/2015
  int DoImportToSpecLocation; // specify whether to import to a set location or not
  double ImportLocation[2]; //coordinates to import cases to
  int DoUpdateCaseDetection,NUpdateCaseDetection, CurrIndUpdateCaseDetect,DoUpdateCaseDetectionByTime,DoUpdateCaseDetectionByCases; //separating update case detection by time or cases - ggilani 08/03/23
  int CaseThresholdUntilUpdateCaseDetection,UpdateCaseDetectionByCasesFlag;
  double CaseDetectionRateAfterThresholdReached;
  double TimeToUpdateCaseDetection[MAX_CHANGE_POINTS], ListUpdateCaseDetection[MAX_CHANGE_POINTS],PreAlertDetectTime,PostAlertDetectTime,DaysToRemoveCapacity,DayExtinct;// UpdatedCaseDetectionRate;
  double DetectTime, DetectTimeHosp, DetectTimeETU, DetectTimeContact, ExtraRecTimeETUMin, ExtraRecTimeETUMax; // detection delays for contact, etu, hospital, community
  double PropUndetectedCommunityCasesDetectedAtDeath, relPropCommDeathDetPostCal, PropUndetectedCommunityCasesDetectedAtDeathInit, DelayCommunityCasesDetectedAtDeath, PropCommDeathDetPostCal; //added this to allow for a proportion of undetected community cases to be detected at death and given safe burials, and time to report: gnedjati 28/07/26
  int DoDistCommDeath, DoDistPropHospDetect, DoDistSeekCare, DoDistSeekCarePostDec, DoDistCommCFR, DoDistVaccSusc, DoDistPropCommDetect;
  double RelCommCFR, RelCommCFRMin, RelCommCFRMax, PropCommDeathMin, PropCommDeathMax, PropHospDetectMin, PropHospDetectMax, PropSeekCareMin, PropSeekCareMax, PropSeekCarePostDecMin, PropSeekCarePostDecMax, VaccSuscMin, VaccSuscMax, PropCommDetectMin, PropCommDetectMax;
  double relPropSeekCarePostCalIntervention, relRedTimeToCarePostCalIntervention; 
  double PropCommDeathDist[MAX_FIXED_SEEDS], PropHospDetectDist[MAX_FIXED_SEEDS], PropSeekCareDist[MAX_FIXED_SEEDS], PropSeekCarePostDecDist[MAX_FIXED_SEEDS], RelCommCFRDist[MAX_FIXED_SEEDS], RelVaccSuscDist[MAX_FIXED_SEEDS], PropCommDetectDist[MAX_FIXED_SEEDS];
  int ChangeTimes[MAX_FIXED_SEEDS], OutbreakDetectionDay[MAX_FIXED_SEEDS];
  double CommEngCellIncThresh, CommRadius, CommRadius2, CE_Prop, TimeToCommunityIntervention;
  int DoControlOutput,DoAgeOutput,DoAdunitOutput,DoInftypeOutput,DoROutput,DoHouseholdOutput,DoCountryOutput,DoSummaryOutput,DoOutputETUCapacity,DoVaccOutput,DoKeyworkerOutput,DoInterventionCapacityOutput, DoDetectionRouteOutput; //added intervention capacities separate to adunit file file
  
  int DoInterruptIntervention,NDaysInterrupt,DaysInterruptIntervention[MAX_CHANGE_POINTS],InterruptIntervention; //extra parameters to model interruptions of intervention: ggilani 08/01/20
} param;

typedef struct BIN_FILE {
	double x,y,pop;
	int cnt,ad;
	} bin_file;

typedef struct BITMAP_HEADER {
  unsigned int filesize;
  unsigned int spare;
  unsigned int boffset;
  unsigned int headersize;
  unsigned int width,height;
  unsigned int PlanesAndBitspp;
  unsigned int compr;
  unsigned int imagesize;
  unsigned int hres,vres;
  unsigned int colours,impcol;
  unsigned char palette[256][4];
} bitmap_header;


