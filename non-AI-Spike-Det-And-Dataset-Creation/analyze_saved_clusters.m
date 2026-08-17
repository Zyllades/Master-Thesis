function analyze_saved_clusters(matFilePath)

% Load saved dataset file
S = load(matFilePath, "clusters", "cluster_bounds", "Fs");

clusters = S.clusters;
cluster_bounds = S.cluster_bounds;
Fs = S.Fs;

n_clusters = length(clusters);

if n_clusters == 0
    fprintf("No clusters found in file.\n");
    return
end

% Duration from stored bounds
durations_samples = cluster_bounds(:,2) - cluster_bounds(:,1);
durations_ms = durations_samples * 1000 / Fs;

avg_duration = mean(durations_ms);
median_duration = median(durations_ms);
longest_duration = max(durations_ms);
shortest_duration = min(durations_ms);

fprintf("Number of clusters: %d\n", n_clusters);
fprintf("Average cluster duration: %.2f ms\n", avg_duration);
fprintf("Median cluster duration: %.2f ms\n", median_duration);
fprintf("Longest cluster duration: %.2f ms\n", longest_duration);
fprintf("Shortest cluster duration: %.2f ms\n", shortest_duration);

end