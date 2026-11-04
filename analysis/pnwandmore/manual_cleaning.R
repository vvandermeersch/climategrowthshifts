# Deal with manual checks
## This script is messy

match_idxs_all_add <- c()
for(f in manualchecks[1:100]){
  
  state <- sub("(\\D*).*", "\\1", f)
  if(!(state %in% states)){next}
  
  dataset <- sub("\\.[^.]*$", "", f)
  # empty datasets, or other issues
  # not critical because they don't span our period of interest (I think?)
  if(dataset %in% c('or042x', 'ut528', 'ca726', 'az580', 'ca581')){next}
  
  rwdat <- dplR::read.rwl(file.path(raw_dir, f), format = 'tucson', verbose = FALSE)
  idrows <- which(rownames(rwdat) %in% as.character(years))
  
  keep <- colSums(!is.na(rwdat[idrows, ])) >= 50
  
  rwdat <- rwdat[, keep]
  idrows <- which(rownames(rwdat) %in% as.character(years))
  
  
  if(length(idrows) < min_nyears){
    next
  }
  print(dataset)
  print(colnames(rwdat))
  
  if(dataset %in% c("az030", 'az069', "az071", "az103")){
    
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = colnames(rwdat), 
        core = 1
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', colnames(rwdat), '_core', 1)
    
  }else if(dataset %in% c("az520", "az524", "az583", 'ca066', 'ca067',
                          'ca073', 'ca076', 'ca082', 'ca084', 'ca085', 'ca087',
                          'ca094', 'ca095', "ca529", "ca530", 'ca610', 'ca611',
                          'ca614', 'ca615', 'ca618', "ca619", "ca620", "ca623",
                          "ca624", 'ca626', "ca629", "ca632", "ca646",
                          "ca653", 'ca657', 'ca658', "ca665", 'ca704',
                          'ca713', 'ca716', 'co531', 'co532', 'co547')){
    
    if(dataset == 'ca657'){
      colnames(rwdat)[colnames(rwdat) == "HAXO2A"] <- "HAX02A"
    }else if(dataset == 'ca704'){
      rwdat <- rwdat[, colnames(rwdat) != "TFTSTD"]
    }
    
    idxs <- dplR::read.ids(rwdat, fix.typos = FALSE, stc = c(3, 2, 1))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', idxs$tree, '_core', idxs$core)
    
  }else if(dataset %in% c("az549")){
    
    colnames(rwdat)[colnames(rwdat) == "PFL23A1"] <- "PFL23D" #treat this as a different core?
    idxs <- dplR::read.ids(rwdat, fix.typos = FALSE, stc = c(3, 2, 1))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', idxs$tree, '_core', idxs$core)
    
  }else if(dataset %in% c("az550", "az557", "az594")){
    
    if(dataset == "az557"){
      colnames(rwdat)[colnames(rwdat) == "ROR06"] <- "ROR06A" 
    }
    
    site <- gsub("^([A-Za-z]+)[0-9]+.*$", "\\1", colnames(rwdat))
    tree <- as.integer(factor(gsub("^([A-Za-z]+[0-9]+)[A-Za-z].*$", "\\1", colnames(rwdat))))
    core <- as.integer(factor(gsub("^[A-Za-z]+[0-9]+(.*)$", "\\1", colnames(rwdat))))
    
    temp <- data.frame(id = colnames(rwdat), site = site, tree = tree, coretemp = core)
    core <- ave(temp$coretemp, temp$site, temp$tree, FUN = function(x) match(x, unique(x)))
    
    idxs <- data.frame(id = colnames(rwdat), tree = tree, core = core)
    colnames(rwdat) <- paste0('tree', idxs$tree, '_core', idxs$core)
    
  }else if(dataset == "az560"){
    
    tree <- ifelse(grepl("-", colnames(rwdat)),
                   gsub("^[A-Za-z]+([0-9]+)-[0-9]+$", "\\1", colnames(rwdat)),
                   gsub("^[A-Za-z]+([0-9]+)[zZ]$", "\\1", colnames(rwdat))
    )
    core <- ifelse(grepl("-", colnames(rwdat)),
                   gsub("^[A-Za-z]+[0-9]+-([0-9]+)$", "\\1", colnames(rwdat)),
                   "1"  
    )
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', tree, '_core', core)
    
    
  }else if(dataset == 'az566'){
    
    tree_label <- ifelse(
      grepl("-",  colnames(rwdat)),
      gsub("^([A-Za-z]+-?)([0-9]+)[A-Za-z]+$", "\\1\\2",  colnames(rwdat)), 
      gsub("^([A-Za-z]+)([0-9]+)[A-Za-z]+$", "\\1\\2",  colnames(rwdat))
    )
    
    core_label <- ifelse(
      grepl("-",  colnames(rwdat)),
      gsub("^[A-Za-z]+-?[0-9]+([A-Za-z]+)$", "\\1",  colnames(rwdat)),
      gsub("^[A-Za-z]+[0-9]+([A-Za-z]+)$", "\\1",  colnames(rwdat))
    )
    
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    idxs <- data.frame(id = colnames(rwdat), tree = tree, core = core)
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', tree, '_core', core)
    
  }else if(dataset %in% c('az570', "az572")){
    
    tree_label <- ifelse(
      grepl("^[0-9]+$", colnames(rwdat)),
      colnames(rwdat),                                        
      gsub("^([A-Za-z]+[0-9]+)[0-9]$", "\\1", colnames(rwdat))
    )
    
    core_label <- ifelse(
      grepl("^[0-9]+$", colnames(rwdat)),
      "1",
      gsub("^[A-Za-z]+[0-9]+([0-9])$", "\\1", colnames(rwdat)) 
    )
    
    tree <- as.integer(factor(tree_label))
    core <- as.integer(core_label)
    idxs <- data.frame(id = colnames(rwdat), tree = tree, core = core)
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset == 'az578'){
    
    ids <- colnames(rwdat)
    ids[ids == "113146"] <- "113461"
    ids[ids == "113147"] <- "113471"
    
    tree_label <- ifelse(
      !grepl("^[0-9]+$", ids),
      gsub("^([A-Za-z]+[0-9]+)[0-9]$", "\\1", ids),
      ifelse(
        substr(ids, 1, 3) %in% c("113", "246"),
        substr(ids, 1, nchar(ids) - 1),
        ids
      )
    )
    
    core_label <- ifelse(
      ! grepl("^[0-9]+$", ids),
      substr(ids, nchar(ids), nchar(ids)),             
      ifelse(
        substr(ids, 1, 3) %in% c("113", "246"),
        substr(ids, nchar(ids), nchar(ids)),
        "1"
      )
    )
    
    tree <- as.integer(factor(tree_label))
    core <- as.integer(core_label)
    idxs <- data.frame(id = colnames(rwdat), modid = ids, tree = tree, core = core)
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', idxs$tree, '_core', idxs$core)
  }else if(dataset == 'az584'){
    
    colnames(rwdat)[colnames(rwdat) == "ROR06"] <- "ROR06A" 
    ids <- colnames(rwdat)
    
    tree_label <- ifelse(
      grepl("wright$|right$", ids),
      ids,                                      
      gsub("^([A-Za-z]+[0-9]+)[A-Za-z]+$", "\\1", ids)  
    )
    
    core_label <- ifelse(
      grepl("wright$|right$", ids),
      "1",
      gsub("^[A-Za-z]+[0-9]+([A-Za-z]+)$", "\\1", ids)
    )
    
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    idxs <- data.frame(id = ids, tree = tree, core = core)
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
  }else if(dataset == 'az589'){
    
    ids <- colnames(rwdat)
    ids[ids == "F3180"] <- "F3180A"
    
    # case where letter suffix = core
    is_letter_core <- grepl("^(TCM|BND|MCD|BC|TP|SNP)[0-9]+[A-Za-z]$", ids) |
      grepl("^BTA[0-9]+[A-Za-z]$", ids) |
      grepl("^F[0-9]+[A-Za-z]$", ids)
    
    # case where last digit = core
    is_digit_core <- grepl("^(NVN|151|183)[0-9]+$", ids)
    
    # everything else = single tree
    tree_label <- ifelse(
      is_letter_core,
      gsub("^(.*[0-9])[A-Za-z]$", "\\1", ids),
      ifelse(
        is_digit_core,
        substr(ids, 1, nchar(ids) - 1),
        ids
      )
    )
    
    core_label <- ifelse(
      is_letter_core,
      gsub("^.*[0-9]([A-Za-z])$", "\\1", ids),
      ifelse(
        is_digit_core,
        substr(ids, nchar(ids), nchar(ids)),
        "1"
      )
    )
    
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    idxs <- data.frame(id = colnames(rwdat), modid = ids, tree = tree, core = core)
    
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset %in% c('az597', 'az603', "az604")){
    
    idxs <- dplR::read.ids(rwdat, fix.typos = FALSE, stc = c(3, 3, 1))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', idxs$tree, '_core', idxs$core)
    
  }else if(dataset %in% c('az598',"az602")){
    
    ids <- colnames(rwdat)
    rwdat <- rwdat[, !grepl("(AW|BE|EW|LW)$", ids)]
    idxs <- dplR::read.ids(rwdat, fix.typos = FALSE, stc = c(3, 3, 1))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = idxs$tree, 
        core = idxs$core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0('tree', idxs$tree, '_core', idxs$core)
    
  }else if(dataset %in% c('az617', 'az618', 'az619', 'az620', 'az621',
                          'az622', 'az623', 'az624', 'ca641', 'ca642',
                          'ca667', 'ca729', 'ca737', 'ca738', 'ca739',
                          'ca740', 'ca744', 'co021')){
    # single-core datasets...
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = as.integer(factor(colnames(rwdat))), 
        core = 1
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", as.integer(factor(colnames(rwdat))), "_core1")
    
  }else if(dataset %in% c('ca505', 'ca508', 'co067')){
    
    
    ids <- colnames(rwdat)
    tree_label <- substr(ids, 1, 5)  
    core_label <- substr(ids, 6, 6)  
    
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset == 'ca608'){ 
    
    # nto very elegant
    ids <- colnames(rwdat)
    tree <- ifelse(ids %in% c("5BR5A", "5BR5B"), 1, as.integer(factor(ids)) + 1)
    core <- ifelse(ids == "5BR5B", 2, 1)
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset %in% c('ca634', 'ca636', 'ca638', 'ca639', 'ca640', 'ca645',
                          'ca687', 'ca709', 'ca711', 'ca715', 'ca723', 'ca724',
                          'mt139', 'co660')){
    ids <- colnames(rwdat)
    
    if(dataset == 'ca639'){
      ids[ids == "LU43"] <- "LU43A"
    }else if(dataset == 'ca640'){
      ids[ids == "HL051"] <- "HL051A"
    }else if(dataset == 'co660'){
      ids[ids == "ccc042"] <- "ccc042A"
    }
    
    tree_label <- gsub("^([A-Za-z]+[0-9]+)[A-Za-z][0-9]?$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9]+([A-Za-z][0-9]?)$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset == 'ca678'){
    
    ids <- colnames(rwdat)
    is_048 <- grepl("^048", ids)
    
    tree_label <- ifelse(is_048, substr(ids, 1, 5), gsub("^([A-Za-z]+[0-9]+)[A-Za-z]$", "\\1", ids))
    core_label <- ifelse(is_048, substr(ids, 6, 6), gsub("^[A-Za-z]+[0-9]+([A-Za-z])$", "\\1", ids))
    
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
  }else if(dataset == 'ca703'){
    
    ids <- colnames(rwdat)
    
    ids[ids == "CLS08"]  <- "CLS08A"
    ids[ids == "CLS12"]  <- "CLS12A"
    ids[ids == "CLS17"]  <- "CLS17A"
    
    ids <- gsub("-", "", ids)
    
    tree_label <- gsub("^([A-Za-z]+[0-9A-Za-z]*[0-9]+)[A-Za-z][0-9]?$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9A-Za-z]*[0-9]+([A-Za-z][0-9]?)$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
  }else if(dataset == 'az585'){
    
    ids <- colnames(rwdat)
    ids[ids == "RCP139"] <- "RCP139A"
    tree_label <- gsub("^([A-Za-z]+[0-9]+)[A-Za-z]$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9]+([A-Za-z])$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset == 'ca710'){
    
    rwdat <- rwdat[, colnames(rwdat) != "RWU02"] # this one is likely duplicated with 'RMU02'...
    
    ids <- colnames(rwdat)
    rwdat <- rwdat[, !duplicated(ids)]
    ids <- ids[!duplicated(ids)]
    
    # rename no-suffix series
    ids[ids == "RMU02"] <- "RMU02A"
    ids[ids == "RWM041"] <- "RWM04A1" # tree RWM04, core 1
    
    tree_label <- gsub("^([A-Za-z]+[0-9]+)[A-Za-z][0-9]?$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9]+([A-Za-z][0-9]?)$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
  }else if(dataset == 'ca719'){
    
    ids <- colnames(rwdat)
    ids[ids == "BMR02"] <- "BMR02A"
    ids[ids == "BMR03"] <- "BMR03A"
    ids[ids == "BMR05"] <- "BMR05A"
    colnames(rwdat) <- ids
    # then same regex as ca634 group
    tree_label <- gsub("^([A-Za-z]+[0-9]+)[A-Za-z][0-9]?$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9]+([A-Za-z][0-9]?)$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }else if(dataset == 'ca720'){
    
    rwdat <- rwdat[, colnames(rwdat) != "RHG32AA"] # hard to say what is this tree? very different from RHG32A
    ids <- colnames(rwdat)
    ids[ids == "RHR04"] <- "RHR04A"
    colnames(rwdat) <- ids
    tree_label <- gsub("^([A-Za-z]+[0-9]+)[A-Za-z][0-9]?$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9]+([A-Za-z][0-9]?)$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
  }else if(dataset %in% c('ca741','ca742')){
    
    ids <- colnames(rwdat)
    tree_label <- gsub("^([A-Za-z]+[0-9]+).*$", "\\1", ids)
    core_label <- gsub("^[A-Za-z]+[0-9]+(.*)$", "\\1", ids)
    tree <- as.integer(factor(tree_label))
    core <- ave(core_label, tree_label, FUN = function(x) match(x, unique(x)))
    match_idxs <-
      data.frame(
        dataset = dataset,
        original_id = colnames(rwdat),
        tree = tree, 
        core = core
      )
    match_idxs_all_add <- rbind(match_idxs_all_add, match_idxs)
    colnames(rwdat) <- paste0("tree", tree, "_core", core)
    
  }
  
  
  # then! add to the ringwidht df
  rwdat <- rwdat[idrows,]
  rwdat$year <- rownames(rwdat)
  rwdat_long <- reshape(rwdat, varying = names(rwdat)[names(rwdat) != "year"],
                        v.names = "rw_mm", timevar = "full_id",
                        times = names(rwdat)[names(rwdat) != "year"],
                        direction = "long")
  
  rwdat_long$tree_id <- sub(".*tree(\\d+)_core.*", "\\1", rwdat_long$full_id)
  rwdat_long$core_id <- sub(".*core(\\d+).*", "\\1", rwdat_long$full_id)
  
  rwdat_long$dataset <- dataset
  rwdat_long <- rwdat_long[, c('dataset', "year", 'full_id', 'tree_id', "core_id", "rw_mm")]
  
  # datasets with obvious errors in the end-of-series marker (should be -9999)
  if(dataset %in% c('ca684', 'ca681', 'ca682', 'ca683', 'ca685', 'ca686', 'ca598',
                    'nv524', 'nv525', 'nv526', 'nv523', 'nv527', 'ca600', 'ca601')){
    rwdat_long$rw_mm <- rwdat_long$rw_mm/10 # all the cores have wrong end-of-series markers
  }
  if(dataset %in% c('or090')){
    stop()
    # coresid <- c('LCF16A', 'LCF30B', 'LCF37B') # three cores obviously have wrong end-of-series markers?
    coresid <- c('LCF16A') # at least one
    rwdat_long[rwdat_long$core_id %in% coresid, 'rw_mm'] <- rwdat_long[rwdat_long$core_id %in% coresid, 'rw_mm']/10
  }
  if(dataset %in% c('mt165')){
    stop()
    # from D. Schook: you should start this tree core series in 1939 (12/08/25 email)
    coresid <- c('LY38A','LY38b' )
    rwdat_long[rwdat_long$core_id %in% coresid & rwdat_long$year < 1939, 'rw_mm'] <- NA
  }
  
  ringwidth_series <- rbind(ringwidth_series, rwdat_long)
  
  
}
write.csv(match_idxs_all_add, '~/match_idxs_all_add.csv')