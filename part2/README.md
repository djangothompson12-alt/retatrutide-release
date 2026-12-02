# Part 2: starting dose, final dose and nausea in the retatrutide trials

A re-analysis of published group-level adverse-event data (not individual patients).

The retatrutide phase 2 obesity trial (Jastreboff et al. 2023, NEJM 389:514, Table 3) randomised two pairs of groups to the same final dose from different starting doses. Logistic regression on the patient counts (7 groups, 407 people) compares which features of the escalation explain nausea. The model fitted on phase 2 is then checked against the phase 3 TRIUMPH-1 trial.

**Replication:** the type 2 diabetes phase 2 trial (Rosenstock et al. 2023, Lancet 402:529, Table 3) used the same design. Across the four matched pairs from both trials, starting at 4 mg rather than 2 mg multiplied the odds of nausea by 3.4 (95% CI 1.9–6.3, CMH p = 0.00008), and the obesity-trial model predicted the diabetes trial out of sample (misfit p = 0.78).

```
python part2/escalation_analysis.py
python part2/replication.py
```

`trial_data.csv` lists the source of every number and marks which escalation schedules are assumed. Exploratory analysis of summary data; not medical advice or a dosing guide.
