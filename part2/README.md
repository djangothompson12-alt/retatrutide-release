# Part 2: starting dose, final dose and nausea in the retatrutide trials

A re-analysis of published group-level adverse-event data (not individual patients).

The retatrutide phase 2 obesity trial (Jastreboff et al. 2023, NEJM 389:514, Table 3) randomised two pairs of groups to the same final dose from different starting doses. Logistic regression on the patient counts (7 groups, 407 people) compares which features of the escalation explain nausea. The model fitted on phase 2 is then checked against the phase 3 TRIUMPH-1 trial.

```
python part2/escalation_analysis.py
```

`trial_data.csv` lists the source of every number and marks which escalation schedules are assumed. Exploratory analysis of summary data; not medical advice or a dosing guide.
