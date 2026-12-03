read("rank_support.gp");
extraPairs=[73,199,487,541,613,757,991,1117,1153,1279,1297,1693,1873,2053,2179,2287,2467,2971,3079,3187,3511,3529,3583,4789,4861];
extraTriples=[[2,73,4861],[2,199,2179],[2,199,2467],[2,199,2971],[2,613,2179],[2,613,2467]];
iferr(for(i=1,#extraPairs,verify([2,extraPairs[i]]));for(i=1,#extraTriples,verify(extraTriples[i])),err,print("FAILED ",err);quit(1));
