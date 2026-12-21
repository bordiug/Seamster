# Собирает ../index.html из core.js + template.html (запуск: python3 src/build.py)
import os
d=os.path.dirname(os.path.abspath(__file__))
core=open(os.path.join(d,'core.js')).read().replace("'use strict';\n","",1)
t=open(os.path.join(d,'template.html')).read()
assert '/*CORE*/' in t
open(os.path.join(d,'..','index.html'),'w').write(t.replace('/*CORE*/',core))
print('built',len(t)+len(core))
