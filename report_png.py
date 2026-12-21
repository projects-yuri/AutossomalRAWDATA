"""Dark report raster layout, using measured text widths and dynamic row heights."""
import re
from i18n import translate
from haplogrupos import haplogroup_line
from interface import DARK_REPORT, SIMILARITY_COLORS
from similaridade import similarity_items, TITLE, LEGEND, NOTE

def render_png(result,path,language,show_references,report_sections,percent,reference_description):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import Rectangle
    from functools import lru_cache
    t=lambda text:translate(text,language)
    c=DARK_REPORT
    ink,muted=c['ink'],c['muted']
    measure=RendererAgg(72,72,72)
    @lru_cache(maxsize=2048)
    def width(text,size,weight):
        return measure.get_text_width_height_descent(text,FontProperties(size=size,weight=weight),ismath=False)[0]/72
    def wrap(runs,max_width,size,weight):
        # Non-breaking short colored runs remain together; measure in inches.
        lines=[[]];w=0.
        for text,color in runs:
            for word in re.findall(r'[^ \t\n]+[ \t]*|[ \t\n]+',text):
                for part in split_word(word,max_width,size,weight):
                    v=width(part,size,weight)
                    if lines[-1] and w+v>max_width:
                        lines.append([]);w=0.
                        part=part.lstrip();v=width(part,size,weight)
                    if part:
                        if lines[-1] and lines[-1][-1][1]==color:
                            prev=lines[-1].pop()[0]
                            lines[-1].append((prev+part,color))
                        else:lines[-1].append((part,color))
                        w+=v
        return lines
    def split_word(word,limit,size,weight):
        if width(word,size,weight)<=limit:return [word]
        out=[];part=''
        for ch in word:
            if part and width(part+ch,size,weight)>limit:
                out.append(part);part=''
            part+=ch
        if part:out.append(part)
        return out
    def draw(lines,x,y,size,weight,step):
        for line in lines:
            at=x
            for text,color in line:
                ax.text(at,y,text,fontsize=size,weight=weight,color=color,va='top',parse_math=False)
                at+=width(text,size,weight)
            y+=step

    title=wrap([(result['name'],ink)],9.1,23,'bold')
    brand_width=width(' — yAdmixture',23,'bold')
    if sum(width(part,23,'bold') for part,_ in title[-1])+brand_width>9.1:
        title.append([('— ',ink),('yAdmixture',c['brand'])])
    else:
        title[-1].extend([(' — ',ink),('yAdmixture',c['brand'])])
    haplo=wrap([(haplogroup_line(result,language),ink)],9.1,13.5,'bold')
    title_step=.41;haplo_step=.29
    top=.36
    haplo_y=top+len(title)*title_step+.19
    start=haplo_y+len(haplo)*haplo_step+.28
    entries=[]
    for section,color,rows,total in report_sections(result):
        band_label=wrap([(t(section),'white')],7.65,14,'bold')
        bh=max(.59,.27*len(band_label)+.26)
        entries.append(('band',bh,color,total,band_label))
        for row in rows:
            label=wrap([(t(row['source']),ink)],7.1,13,'bold')
            items=similarity_items(result,row)
            sim=None
            sim_height=0.
            if items:
                heading=wrap([('✦ '+t(TITLE)+':',muted)],8.42,10,'normal')
                candidates=[(SIMILARITY_COLORS[tier],wrap([(t(name),SIMILARITY_COLORS[tier])],8.05,10,'normal'))
                            for name,tier in items]
                sim=(heading,candidates)
                sim_height=.08+.21*len(heading)+.045+sum(.21*len(lines)+.025 for _,lines in candidates)
            desc=wrap([(reference_description(row,result,language=language),muted)],8.6,9,'normal') if show_references else []
            rh=.34+.27*len(label)+sim_height+(.1+.19*len(desc) if desc else 0)
            entries.append(('row',rh,color,row['percent'],(label,sim,desc)))
    notes=[]
    for item in result.get('unavailable_references',[]):
        notes+=wrap([(t(item['label'])+': '+t(item['reason']),muted)],9.1,9,'normal')
    if result.get('similarity'):
        notes+=wrap([(t(LEGEND)+'. '+t(NOTE),muted)],9.1,9,'normal')
    height=start+sum(x[1] for x in entries)+(.24+.20*len(notes) if notes else .18)
    fig=plt.figure(figsize=(10,height),facecolor=c['background'])
    ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,10);ax.set_ylim(height,0);ax.axis('off')
    draw(title,.45,top,23,'bold',title_step)
    draw(haplo,.45,haplo_y,13.5,'bold',haplo_step)
    y=start
    for kind,h,color,val,data in entries:
        if kind=='band':
            ax.add_patch(Rectangle((0,y),10,h,color=color))
            draw(data,.45,y+(h-.27*len(data))/2,14,'bold',.27)
            ax.text(9.55,y+h/2,percent(val,language),fontsize=17,weight='bold',color='white',va='center',ha='right',parse_math=False)
        else:
            label,sim,desc=data
            ax.scatter([.57],[y+.27],s=65,color=color,edgecolors='#ffffff50',linewidths=.6)
            draw(label,.9,y+.16,13,'bold',.27)
            ax.text(9.55,y+.15,percent(val,language),fontsize=17,weight='bold',color=ink,va='top',ha='right',parse_math=False)
            cursor=y+.16+.27*len(label)
            if sim:
                heading,candidates=sim
                cursor+=.08
                draw(heading,1.05,cursor,10,'normal',.21)
                cursor+=.21*len(heading)+.045
                for bullet_color,lines in candidates:
                    ax.text(1.25,cursor,'•',fontsize=10,color=bullet_color,va='top',parse_math=False)
                    draw(lines,1.48,cursor,10,'normal',.21)
                    cursor+=.21*len(lines)+.025
            if desc:
                cursor+=.10
                draw(desc,.9,cursor,9,'normal',.19)
            ax.plot([.9,9.55],[y+h-.03,y+h-.03],color=c['edge'],lw=.8)
        y+=h
    if notes:draw(notes,.45,y+.10,9,'normal',.20)
    fig.savefig(path,dpi=180,facecolor=c['background']);plt.close(fig)
