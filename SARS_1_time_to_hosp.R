# original data: time from onset to admission (Leung2004)
# before or at symptom onset: 336
# day 1: 226
# day 2-3: 554
# day 4-5: 337
# day 6-7: 179
# day >=8: 123
# total number of cases: 1755

# transform data so that cases are uniformly distributed in interval to smooth things out
# and help make sense of the end points
day <- c(-1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
num_cases_vec <- c(336/2, 336/2, 226, 554/2, 554/2, 337/2, 337/2, 179/2, 179/2, 123/2, 123/2)
num_cases <- sum(num_cases_vec)

plot(day, num_cases_vec)

case_counts <- c()

for(i in 1:length(day)){
  case_counts <- c(case_counts, rep(day[i], num_cases_vec[i]))
}

print(mean(case_counts))
print(sd(case_counts))

