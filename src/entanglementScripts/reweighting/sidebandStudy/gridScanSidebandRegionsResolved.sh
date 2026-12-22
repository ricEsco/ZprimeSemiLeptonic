for chi2 in 30 16 9; 
  do for nj in 2 3 4 5; 
    do
      cat=Resolved_Chi2lt${chi2}_Njet${nj}plus
      python3 scanSidebandRegionsResolved.py /data/dust/group/cms/zprime-uhh/Presel_SC/UL18/StrengthMaps_UL18.root --migration-file migration_fromTree_UL18.root --topologies Merged $cat --sigma-f 0.15 --csv scan_${cat}.csv > scan_${cat}.txt
    done; 
  done