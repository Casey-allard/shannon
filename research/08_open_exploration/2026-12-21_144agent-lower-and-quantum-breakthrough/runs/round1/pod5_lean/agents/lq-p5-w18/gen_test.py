rows = []
for line in open('../../../../../seeds/d5_M367.txt'):
    line=line.strip()
    if line:
        rows.append(tuple(map(int,line.split())))
print(len(rows), rows[:3])
