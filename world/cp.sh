# KEPCO monthly report No. 550 (August 2024), copy at Stanford: settlement prices by element (SMP, SEP+MEP, CP)
curl -sSL --max-time 200 -o /tmp/k.pdf http://large.stanford.edu/courses/2024/ph240/jeong1/docs/kepco-550.pdf; file /tmp/k.pdf; ls -l /tmp/k.pdf
pdftotext -layout /tmp/k.pdf /tmp/k.txt; pdfinfo /tmp/k.pdf | grep Pages
python3 - <<'P'
t=open('/tmp/k.txt').read().split('\f')
for i,p in enumerate(t):
    if 'SEP' in p or 'SMP' in p or '정산단가' in p or ('전력구입' in p and '종합' in p): print('=== page',i+1); print(p[:6000])
P
