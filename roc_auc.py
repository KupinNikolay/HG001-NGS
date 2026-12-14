"""ROC AUC и точки Precision–Recall по разметке PASS-вызовов HG001 в hap.py."""
import argparse
import gzip
import json
import math
from collections import Counter
from pathlib import Path

# Контрольные числа QUERY.TP и QUERY.FP из результатов hap.py.
# При наличии только summary.csv число TP равно TOTAL - FP - UNK на стороне QUERY.
EXPECTED = {
    'A': {'SNP': (44427, 2575), 'INDEL': (3625, 776)},
    'B': {'SNP': (44412, 2555), 'INDEL': (3623, 792)},
    'C': {'SNP': (44692, 2800), 'INDEL': (3586, 735)},
}
PATHS = {
    'A': 'benchmark/main/HG001.panel_giab.bg.vcf.gz',
    'B': 'experiments/nextera_L001/benchmark/HG001.panel_giab.vcf.gz',
    'C': 'experiments/hisat3n_ct/benchmark/HG001.panel_giab.vcf.gz',
}
TRUTH = {
    'A': {'SNP': (44422, 1610), 'INDEL': (3591, 1285)},
    'B': {'SNP': (44407, 1625), 'INDEL': (3587, 1289)},
    'C': {'SNP': (44553, 1479), 'INDEL': (3505, 1372)},
}


def scores(path):
    """Группируем раздельно TRUTH и QUERY, включая сложные соответствия между записями."""
    counts = {kind: {'TP': Counter(), 'FP': Counter(), 'truth': Counter(), 'FN': 0}
              for kind in ('SNP', 'INDEL')}
    with gzip.open(path, 'rb') as f:
        for line in f:
            if line.startswith(b'#CHROM'):
                fields = line.rstrip().split(b'\t')
                if fields[-2:] != [b'TRUTH', b'QUERY']:
                    raise ValueError(f'{path}: нужен VCF после hap.py с TRUTH и QUERY')
                break
        else:
            raise ValueError(f'{path}: не найден заголовок VCF')
        for line in f:
            # В файле более 98% вызовов не оцениваются. Их можно пропустить до разбора FORMAT.
            if b':TP:' not in line and b':FP:' not in line and b':FN:' not in line:
                continue
            _, fmt, truth, query = line.rstrip().rsplit(b'\t', 3)
            ref = dict(zip(fmt.split(b':'), truth.split(b':')))
            if ref[b'BD'] in (b'TP', b'FN'):
                tc = counts[ref[b'BVT'].decode()]
                if ref[b'BD'] == b'FN':
                    tc['FN'] += 1
                else:
                    score = float(ref[b'QQ'])
                    if not math.isfinite(score):
                        raise ValueError(f'{path}: отсутствует TRUTH.QQ для TP')
                    tc['truth'][score] += 1
            row = dict(zip(fmt.split(b':'), query.split(b':')))
            label = row[b'BD'].decode()
            if label not in ('TP', 'FP'):
                continue
            kind = row[b'BVT'].decode()
            if kind not in counts:
                continue
            value = float(row[b'QQ'])
            if not math.isfinite(value):
                raise ValueError(f'{path}: отсутствует числовой QQ')
            counts[kind][label][value] += 1
    return counts


def curve(counts):
    """Один порог на группу равных баллов. Трапеции в единицах числа пар."""
    yes, no = counts['TP'], counts['FP']
    p, n = sum(yes.values()), sum(no.values())
    if not p or not n:
        raise ValueError('Для ROC нужны оба класса')
    support = counts['truth']
    # Порядок колонок: порог, сохранившиеся QUERY.TP, QUERY.FP, TRUTH.TP.
    points = [[None, 0, 0, 0]]
    keep_p = keep_n = keep_t = area2 = 0
    for q in sorted(set(yes) | set(no) | set(support), reverse=True):
        # Высоты трапеции — число TP до и после добавления очередного класса QUAL.
        area2 += no[q] * (2 * keep_p + yes[q])
        keep_p += yes[q]
        keep_n += no[q]
        keep_t += support[q]
        points.append([q, keep_p, keep_n, keep_t])
    return dict(p=p, n=n, auc=area2 / (2 * p * n), truth=keep_t + counts['FN'], points=points)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in PATHS:
        parser.add_argument('--' + key, type=Path, help='VCF hap.py для прогона ' + key)
    parser.add_argument('--out', type=Path, default=Path('HG001_ROC_AUC.html'))
    parser.add_argument('--data', type=Path, help='Точки ROC и PR для итогового отчёта, .json')
    args = parser.parse_args()
    inputs = {k: getattr(args, k) for k in PATHS if getattr(args, k)}
    if not inputs:
        inputs = {k: Path(v) for k, v in PATHS.items()}
    for key, path in inputs.items():
        if not path.is_file():
            parser.error(f'Нет файла {key}: {path}')
    if args.out.suffix.lower() != '.html':
        parser.error('Для отчёта укажите файл .html')
    if args.data and args.data.suffix.lower() != '.json':
        parser.error('Для данных укажите файл .json')
    results = {}
    for key, path in inputs.items():
        results[key] = {}
        for kind, counts in scores(path).items():
            z = curve(counts)
            if (sum(counts['truth'].values()), counts['FN']) != TRUTH[key][kind]:
                raise ValueError(f'{key} {kind}: числа TRUTH.TP/FN расходятся с hap.py')
            if (z['p'], z['n']) != EXPECTED[key][kind]:
                raise ValueError(f'{key} {kind}: числа TP/FP не совпадают со сводкой HG001, проверьте прогон и файл')
            results[key][kind] = z
            print(f"{key} {kind}: TP={z['p']}, FP={z['n']}, ROC AUC={z['auc']:.6f}", flush=True)
    data = json.dumps(results, allow_nan=False, separators=(',', ':'))
    if args.data:
        args.data.write_text(data, encoding='utf8')
    args.out.write_text(HTML.replace('@@DATA@@', data), encoding='utf8')
    print(args.out)


HTML = r'''<!doctype html>
<html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>HG001 · ROC AUC для фильтрации по QUAL</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#1b3441;background:#f8f9f6;font:16px/1.53 "Segoe UI",sans-serif;font-variant-numeric:tabular-nums}main{max-width:980px;margin:auto;padding:38px 28px}
h1{font:normal clamp(31px,5vw,47px)/1.14 Georgia;margin:13px 0}h2{font-size:20px;margin-top:27px}
header{color:#146a62;font:600 13px monospace;letter-spacing:1px}p{max-width:83ch}section{border:1px solid #d5e0dc;border-radius:12px;padding:22px;background:white}
button{color:#175b54;background:#edf3f0;padding:9px 16px;font:600 15px "Segoe UI";border:none;border-radius:7px;cursor:pointer}button[aria-pressed=true]{color:white;background:#12675f}
.output{display:grid;grid-template-columns:1.27fr 1fr;gap:22px;align-items:center}svg{width:100%;display:block}input{width:100%;accent-color:#12675f}
.legend{display:flex;flex-wrap:wrap;gap:13px;margin:12px 0;font-size:14px}.k{padding:10px 0;border-top:1px solid #d8e2de}.k strong{display:flex;justify-content:space-between;align-items:center;gap:6px}.k small{display:block;margin:4px 0}.auc{font-size:20px}label{display:flex;justify-content:space-between;gap:8px;font-weight:600}small,footer{font-size:14px;color:#465e64}footer{margin-top:24px;border-top:1px solid #c0d0cc;padding:14px 0}a{color:#12675f}table{width:100%;border-collapse:collapse;font-size:15px}th,td{text-align:right;border-bottom:1px solid #d5e0dc;padding:8px 6px}th:first-child,td:first-child{text-align:left}code{font:14px monospace}tr:last-child td{border-bottom:none}
@media(max-width:710px){.output{grid-template-columns:1fr;gap:5px}main{padding:22px 13px}section{padding:13px}body{font-size:15px}th,td{font-size:13px;padding:7px 3px}}
@media print{main{padding:0}section,table{break-inside:avoid}body{background:white}input,button[aria-pressed=false]{display:none}}
</style>
<main><header>HG001 &nbsp; / &nbsp; GIAB v4.2.1 &nbsp; / &nbsp; GRCh38</header>
<h1>Как QUAL разделяет верные и ложные вызовы</h1>
<p>Для каждого прогона рассмотрены только записи Clair3 с фильтром PASS, которым hap.py присвоил TP или FP. Передвиньте порог качества, чтобы увидеть, сколько вызовов каждого класса останется.</p>
<section><button aria-pressed="true" data-t="SNP">SNP</button> <button aria-pressed="false" data-t="INDEL">Инделы</button>
<div class="legend"></div>
<div class="output"><div id="plot"></div><div><label for="q">Порог QUAL <output id="out"></output></label>
<input id="q" type="range" min="0" max="60" step="0.01" value="10"><div id="summary"></div>
<small>Точки на линиях соответствуют выбранному порогу. Серый пунктир показывает случайное ранжирование, AUC = 0,5.</small></div></div></section>
<h2>Число вызовов до дополнительной фильтрации</h2>
<table><thead><tr><th>Прогон</th><th>Тип</th><th>TP</th><th>FP</th><th>ROC AUC</th></tr></thead><tbody></tbody></table>
<h2>Как читать результат</h2>
<p>Верхний левый угол соответствует идеальному разделению. По вертикали отложена доля сохранённых подтверждённых вызовов, по горизонтали — доля сохранённых ложных вызовов. Обе доли рассчитаны относительно исходного числа вызовов своего класса.</p>
<p>Площадь под кривой равна вероятности, что случайный TP имеет более высокий QUAL, чем случайный FP, с половиной веса при равенстве. Площадь рассчитана по всем уникальным порогам, включая крайние точки. Порог 10 выбран для примера.</p>
<p><b>Границы оценки.</b> Пропущенные варианты GIAB, вызовы за пределами оценки и записи, отсеянные до PASS, сюда не входят. Эта ROC характеризует ранжирование уже полученных вызовов. Для оценки обнаружения вариантов по всей доверенной части панели используются полнота, точность и F1 из hap.py.</p>
<footer>Входные данные — аннотированные VCF hap.py. Для образца QUERY использованы BD (метка), BVT (тип) и QQ (QUAL). Одна запись QUERY даёт одно наблюдение. 
<a href="https://github.com/Illumina/hap.py/blob/master/doc/happy.md">Формат hap.py</a> · <a href="https://scikit-learn.org/stable/modules/generated/sklearn.metrics.roc_curve.html">Определение ROC</a></footer>
</main><script>
const data=@@DATA@@, el=s=>document.querySelector(s), keys=Object.keys(data), names={A:'HISAT2 · база',B:'HISAT2 · Nextera',C:'HISAT-3N · Nextera'},colors={A:'#106b60',B:'#3659ac',C:'#b44320'};
const num=(n,i=0)=>n.toLocaleString('ru-RU',{minimumFractionDigits:i,maximumFractionDigits:i}), pc=v=>num(100*v,2)+'%';
let type='SNP', base='';
el('.legend').innerHTML=keys.map(k=>'<b style="color:'+colors[k]+'">'+k+' · '+names[k]+'</b>').join('');
el('tbody').innerHTML=keys.map(k=>Object.entries(data[k]).map(([t,d])=>'<tr><td>'+k+'</td><td>'+t+'</td><td>'+num(d.p)+'</td><td>'+num(d.n)+'</td><td>'+num(d.auc,5)+'</td></tr>').join('')).join('');
const X=x=>59+350*x, Y=y=>363-350*y;
function graph(){
 base='<svg viewBox="0 0 430 422" role="img" aria-label="ROC для '+type+'" font-size="13" fill="#314b57">';
 for(let i=0;i<=5;i++){
  const x=X(i/5),y=Y(i/5);
  base+='<path d="M59 '+y+'H409 M'+x+' 13V363" fill="none" stroke="#dce4e1"/><text x="'+x+'" y="383" text-anchor="middle">'+20*i+'%</text><text x="51" y="'+(y+5)+'" text-anchor="end">'+20*i+'%</text>';
 }
 base+='<path d="M59 363 L409 13" stroke="#839395" stroke-dasharray="5 6"/><text x="234" y="410" text-anchor="middle">Сохранено ложных вызовов (FPR)</text><text transform="translate(12 188) rotate(-90)" text-anchor="middle">Сохранено верных вызовов (TPR)</text>';
 let maxQ=0;
 for(const k of keys){
  const z=data[k][type];maxQ=Math.max(maxQ,z.points[1][0]);
  base+='<path fill="none" stroke="'+colors[k]+'" stroke-width="2.2" d="'+z.points.map(([q,p,n],i)=>(i?'L':'M')+X(n/z.n).toFixed(3)+' '+Y(p/z.p).toFixed(3)).join('')+'"/>';
 }
 el('#q').max=Math.ceil(maxQ)+1;
 update();
}
function update(){
 const threshold=+el('#q').value;
 el('#out').textContent='≥ '+num(threshold,2);
 el('#summary').innerHTML=keys.map(k=>{
  const z=data[k][type];let p=0,n=0;
  for(let i=1;i<z.points.length && z.points[i][0]>=threshold;i++){p=z.points[i][1];n=z.points[i][2]}
  return '<div class="k"><strong style="color:'+colors[k]+'">'+k+' · AUC <span class="auc">'+num(z.auc,5)+'</span></strong><small>TP осталось <b>'+num(p)+' из '+num(z.p)+' · '+pc(p/z.p)+'</b></small><small>FP осталось <b>'+num(n)+' из '+num(z.n)+' · '+pc(n/z.n)+'</b></small></div>';
 }).join('');
 const svg=el('svg');
 if(!svg||svg.dataset.type!==type) el('#plot').innerHTML=base+'<g id="markers"></g></svg>';
 el('svg').dataset.type=type;
 el('#markers').innerHTML=keys.map(k=>{
  const z=data[k][type];let i=0;
  while(i+1<z.points.length&&z.points[i+1][0]>=threshold)i++;
  return '<circle cx="'+X(z.points[i][2]/z.n)+'" cy="'+Y(z.points[i][1]/z.p)+'" r="5" stroke="white" fill="'+colors[k]+'"/>';
 }).join('');
}
for(const btn of document.querySelectorAll('button'))btn.onclick=()=>{type=btn.dataset.t;for(const b of document.querySelectorAll('button'))b.setAttribute('aria-pressed',String(b===btn));graph()};
el('#q').oninput=update;graph();
</script></html>'''

if __name__ == '__main__':
    main()
