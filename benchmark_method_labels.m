function labels = benchmark_method_labels(methods)
labels = string(methods);
labels(labels=="Xu") = "Xu et al. (2016)";
labels(labels=="Zhang") = "Zhang et al. (2021)";
labels(labels=="Capone") = "Capone et al. (2023)";
end
