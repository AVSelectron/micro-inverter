import os

svg = f"""
<svg xmlns='http://www.w3.org/2000/svg' width='900' height='280'>
  <defs>
    <style>
      .wire {{ stroke:#000; stroke-width:2; fill:none; }}
      .label {{ font-family:Arial, sans-serif; font-size:18px; text-anchor:middle; }}
      .label-small {{ font-family:Arial, sans-serif; font-size:16px; text-anchor:middle; }}
    </style>
  </defs>

  <line x1='40' y1='140' x2='120' y2='140' class='wire'/>
  <path d='M 120 140 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <line x1='220' y1='140' x2='250' y2='140' class='wire'/>
  <text x='170' y='110' class='label'>L_lt</text>

  <path d='M 250 140 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <line x1='350' y1='140' x2='380' y2='140' class='wire'/>
  <text x='300' y='110' class='label'>L_fb</text>

  <path d='M 380 140 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <line x1='480' y1='140' x2='510' y2='140' class='wire'/>
  <text x='430' y='110' class='label'>L_f1</text>

  <circle cx='510' cy='140' r='4' fill='#000'/>
  <line x1='510' y1='140' x2='510' y2='60' class='wire'/>
  <line x1='510' y1='140' x2='510' y2='220' class='wire'/>

  <line x1='510' y1='60' x2='580' y2='60' class='wire'/>
  <line x1='620' y1='60' x2='690' y2='60' class='wire'/>
  <line x1='580' y1='20' x2='580' y2='100' class='wire'/>
  <line x1='620' y1='20' x2='620' y2='100' class='wire'/>
  <text x='580' y='15' class='label-small'>C_fb</text>

  <line x1='510' y1='90' x2='650' y2='90' class='wire'/>
  <line x1='650' y1='40' x2='650' y2='140' class='wire'/>
  <line x1='650' y1='40' x2='720' y2='40' class='wire'/>
  <line x1='720' y1='40' x2='720' y2='140' class='wire'/>
  <line x1='650' y1='140' x2='720' y2='140' class='wire'/>
  <text x='690' y='20' class='label-small'>C_f</text>

  <line x1='510' y1='220' x2='640' y2='220' class='wire'/>
  <path d='M 640 220 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <line x1='740' y1='220' x2='770' y2='220' class='wire'/>
  <text x='690' y='190' class='label-small'>L_g</text>
  <rect x='770' y='200' width='30' height='40' fill='none' stroke='#000' stroke-width='2'/>
  <text x='785' y='195' class='label-small'>R_g</text>
  <line x1='800' y1='220' x2='850' y2='220' class='wire'/>
  <circle cx='850' cy='220' r='4' fill='#000'/>
  <text x='850' y='250' class='label-small'>Z_ac (short for f &gt; f_ac)</text>
  <line x1='850' y1='220' x2='850' y2='140' class='wire'/>

  <line x1='720' y1='60' x2='850' y2='60' class='wire'/>
  <line x1='850' y1='60' x2='850' y2='140' class='wire'/>

  <line x1='850' y1='140' x2='880' y2='140' class='wire'/>
  <path d='M 880 140 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <text x='930' y='110' class='label'>L_f1</text>
  <line x1='980' y1='140' x2='1010' y2='140' class='wire'/>
  <path d='M 1010 140 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <text x='1060' y='110' class='label'>L_fb</text>
  <line x1='1110' y1='140' x2='1140' y2='140' class='wire'/>
  <path d='M 1140 140 c 10 -25 40 -25 50 0 c 10 25 40 25 50 0' class='wire'/>
  <text x='1190' y='110' class='label'>L_lt</text>
</svg>
"""

os.makedirs('Figures', exist_ok=True)
with open('Figures/network_z.svg', 'w') as f:
    f.write(svg)
print('Saved Figures/network_z.svg')
