import re,glob,html
def read(f):
 x=' '.join(html.unescape(re.sub('<[^>]+>',' ',open(f,encoding='latin1').read())).split())
 return x
if __name__=='__main__':
 for f in sorted(glob.glob('*.htm')):
    x=read(f)
    lines=[x[max(0,m.start()-12):m.start()+130] for m in re.finditer(r'corolla|keel|ray florets|ray flowers|standard |flowers |disc florets|disk florets',x,re.I)]
    print(f,' / '.join(lines)[:310])
