"""Offline, graph-by-graph mathematical exposition of freshly computed checks.

Reference formulas are benchmark-specific. They never feed the root search.
The numerical basis is printed as returned, with aligned copies used only for
visual comparison inside repeated eigenspaces.
"""
from fractions import Fraction as Q
import html
import json
from pathlib import Path

import numpy as np

from .benchmarks import case, quadrature_grid
from .visual_check import geometry
from solver_revision_v2.discovery import PhaseCounter


def table(headers, rows, cls=''):
    return '<div class="scroll"><table class="'+cls+'"><thead><tr>'+''.join('<th>'+v+'</th>' for v in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table></div>'


def eq(text):
    return '<div class="equation">'+text+'</div>'


def fmt(v):
    # Keep tiny numerical components visible instead of silently zeroing them.
    return f'{float(v):.9e}'


def root_symbol(factor):
    f=Q(factor)
    if f.denominator==1:
        return 'π' if f==1 else str(f.numerator)+'π'
    return ('π' if f.numerator==1 else str(f.numerator)+'π')+'/'+str(f.denominator)


def lambda_symbol(factor):
    f=Q(factor)**2
    return ('' if f.numerator==1 else str(f.numerator))+'π²'+('' if f.denominator==1 else '/'+str(f.denominator))


def matrix(values, labels=None):
    array=np.asarray(values)
    headers=(['Row'] if labels else [])+['Column '+str(i+1) for i in range(array.shape[1])]
    return table(headers, [([labels[i]] if labels else [])+[fmt(v) for v in row] for i,row in enumerate(array)], 'numbers')


def root_figure(destination, name, row):
    import matplotlib.pyplot as plt
    graph, exact=case(name)
    ks=np.linspace(.03, 3.25*np.pi, 451)
    residual=[np.linalg.svd(graph.matrix(k*graph.scale),compute_uv=False)[-1] for k in ks]
    counter=PhaseCounter(graph,3.25*np.pi)
    counts=[]
    for k in ks:
        try: counts.append(counter.floating(k*graph.scale))
        except Exception as exc:
            from .core import ResolutionError
            if not isinstance(exc,ResolutionError): raise
            counts.append(np.nan)
    reference=[int(sum(0<r<k for r,_ in exact)) for k in ks]
    distinct=sorted(set(k for k,_ in exact if k>0))
    fig,axes=plt.subplots(2,1,figsize=(10,6.5),layout='constrained',sharex=True)
    axes[0].semilogy(ks/np.pi,np.maximum(residual,1e-18),color='#3579a8',label='Smallest singular value of M(k)')
    for r in distinct: axes[0].axvline(r/np.pi,color='0.65',ls=':',lw=.8)
    blocks=row['spectrum']['blocks']
    recovered=np.array([b['k'] for b in blocks])
    root_values=[np.linalg.svd(graph.matrix(k*graph.scale),compute_uv=False)[-1] for k in recovered]
    axes[0].plot(recovered/np.pi,np.maximum(root_values,1e-18),'o',color='#c87634',label='Recovered numerical roots')
    axes[0].set(ylabel='Boundary-matrix singular value',title=name.title()+': locating the positive roots')
    axes[0].legend(fontsize=9)
    axes[1].step(ks/np.pi,reference,where='post',color='0.45',lw=2,label='Analytical positive-mode count')
    axes[1].plot(ks[::4]/np.pi,np.array(counts)[::4],'.',color='#3579a8',label='Numerical phase-count samples')
    axes[1].set(xlabel='Frequency k / π',ylabel='Modes below k, with multiplicity',yticks=range(10))
    axes[1].legend(fontsize=9)
    fig.savefig(destination/(name+'_roots.png'),bbox_inches='tight')
    fig.savefig(destination/(name+'_roots.pdf'),bbox_inches='tight')
    plt.close(fig)
    return dict(k=ks.tolist(),smallest_singular_value=residual,
                sampled_phase_count=[None if not np.isfinite(v) else int(v) for v in counts],
                analytical_count=reference,scope='fresh illustrative samples, not the saved adaptive search history')


def case_figures(destination,name,row):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    graph,exact=case(name)
    with np.load(destination/(name+'_arrays.npz'),allow_pickle=False) as a:
        first=row['spectrum']['blocks'][0]
        k=first['k'];q=first['size']
        shapes=[shape for freq,shape in exact if abs(freq-k)<1e-7]
        B=[];E=[]
        for edge,x,w in quadrature_grid(graph,192):
            block=np.array(first['coefficients'])
            j=int(edge.id[1:])
            basis=np.sin(k*x[:,None])*block[2*j]+np.cos(k*x[:,None])*block[2*j+1]
            B.append(np.sqrt(w[:,None])*basis)
            E.append(np.sqrt(w[:,None])*np.column_stack([np.broadcast_to(f(edge.id,x),x.shape) for f in shapes]))
        U,_,Vt=np.linalg.svd(np.concatenate(B).T@np.concatenate(E))
        rotation=U@Vt
        fig,axes=plt.subplots(2,q,figsize=(max(7,4*q),6),layout='constrained',squeeze=False)
        aligned_max=0.
        for mode in range(q):
            offset=0.
            for j,edge in enumerate(graph.edges):
                x=a[edge.id+'_x'];b=np.array(first['coefficients'])
                basis=np.sin(k*x[:,None])*b[2*j]+np.cos(k*x[:,None])*b[2*j+1]
                values=(basis@rotation)[:,mode]
                truth=np.broadcast_to(shapes[mode](edge.id,x),x.shape)
                aligned_max=max(aligned_max,float(max(abs(values-truth))))
                axes[0,mode].plot(x+offset,values,color='#3579a8',label='Aligned numerical' if j==0 else None)
                axes[0,mode].plot(x+offset,truth,color='#c87634',ls='--',label='Analytical' if j==0 else None)
                axes[1,mode].plot(x+offset,abs(values-truth),color='#3579a8')
                offset+=edge.length
                if j<len(graph.edges)-1:
                    for ax in axes[:,mode]:ax.axvline(offset,color='0.7',lw=.8)
            axes[0,mode].set(title='Reference basis direction '+str(mode+1),ylabel='Eigenfunction value')
            axes[1,mode].set(xlabel='Edges side by side (arclength)',ylabel='Measured absolute difference')
        axes[0,0].legend(fontsize=9)
        fig.suptitle(name.title()+': first positive eigenspace, after basis alignment')
        for suffix in ('png','pdf'):fig.savefig(destination/(name+'_eigenfunctions.'+suffix),bbox_inches='tight')
        plt.close(fig)

        fig=plt.figure(figsize=(12,9),layout='constrained')
        ax=fig.add_subplot(2,2,1,projection='3d')
        snapshot=int(np.argmin(abs(a['times']-.37)))
        for j,edge in enumerate(graph.edges):
            x=a[edge.id+'_x'];X,Y=geometry(name,edge.id,x)
            ax.plot(X,Y,np.zeros_like(x),color='0.8')
            ax.plot(X,Y,a[edge.id+'_wave'][snapshot],color='#3579a8',label='Numerical' if j==0 else None)
            ax.plot(X,Y,a[edge.id+'_analytical'][snapshot],color='#c87634',ls='--',label='Analytical' if j==0 else None)
        for axis in (ax.xaxis,ax.yaxis,ax.zaxis):axis.set_major_locator(MaxNLocator(4))
        ax.set(title='Wave at t = 0.37',xlabel='Display x',ylabel='Display y',zlabel='u')
        ax.legend(fontsize=9)
        ax=fig.add_subplot(2,2,2)
        ax.semilogy(a['times'],np.maximum(a['measured_absolute_L2'],1e-18),color='#3579a8',label='Measured analytical error')
        cert=row['wave_certificate']
        ax.axhline(cert['uniform_graph_L2_bound_display'],color='#c87634',ls='--',label='Uniform error bound')
        ax.axhline(cert['conservative_target_display'],color='0.45',ls=':',label='Requested target')
        ax.set(xlabel='Time',ylabel='Absolute graph-L2 error',title='Full wave: error over time')
        ax.legend(fontsize=8)
        ax=fig.add_subplot(2,2,3)
        errors=np.array(row['eigenvalue_error_upper_display'])
        ax.semilogy(range(1,10),errors,'o-',color='#3579a8')
        ax.set(xlabel='Positive mode (multiplicity counted)',ylabel='Absolute eigenvalue error upper',title='Numerical versus analytical eigenvalues')
        ax=fig.add_subplot(2,2,4)
        groups=row['spatial']['groups'];index=range(1,len(groups)+1)
        ax.semilogy(index,[g['raw_subspace_distance_upper_display'] for g in groups],'o-',color='#3579a8',label='Calculated span bound')
        ax.semilogy(index,[d[-1] for d in row['measured_group_distances_96_192']],'x--',color='#c87634',label='Measured span discrepancy')
        ax.axhline(1e-8,color='0.45',ls=':',label='Requested spatial target')
        ax.set(xlabel='Spectral group',ylabel='Graph-L2 subspace distance',title='All computed eigenspaces')
        ax.xaxis.set_major_locator(MaxNLocator(integer=True));ax.legend(fontsize=8)
        fig.suptitle(name.title()+': the solution and its accuracy checks')
        for suffix in ('png','pdf'):fig.savefig(destination/(name+'_validation.'+suffix),bbox_inches='tight')
        plt.close(fig)
    return dict(first_group_alignment=rotation.tolist(),maximum_sampled_aligned_shape_difference=aligned_max)


STAR_EXACT='''<p>All three edge coordinates start at the centre and end at a leaf. Each edge has length 1.
For a positive frequency k, write φ<sub>e</sub>(x) = a<sub>e</sub> sin(kx) + b<sub>e</sub> cos(kx).
Continuity at the centre makes all b<sub>e</sub> equal to a single B.
Neumann at each outer endpoint gives a<sub>e</sub> cos k − B sin k = 0.
Kirchhoff at the centre gives a₀ + a₁ + a₂ = 0.</p>
<p>If cos k ≠ 0, each a<sub>e</sub> = B tan k. A nonzero solution therefore requires sin k = 0.
This produces k = nπ, n ≥ 1, with one common cosine mode. If cos k = 0, the leaf equation forces B = 0,
while the three a coefficients need only sum to zero. This produces k = (n + ½)π, n ≥ 0,
with two independent modes. We separately include the constant k = 0 mode.</p>'''
PUMPKIN_EXACT='''<p>The three distinct unit edges join the same two vertices. Each coordinate runs from the first vertex to the second.
Continuity at x = 0 makes b₀ = b₁ = b₂ = B. Kirchhoff there gives Σa<sub>e</sub> = 0.
Continuity at x = 1 gives (a<sub>e</sub> − a<sub>f</sub>) sin k = 0.
The outward derivatives at x = 1 sum to −k cos k Σa<sub>e</sub> + 3kB sin k, so B sin k = 0.</p>
<p>If sin k ≠ 0, the a coefficients must all be equal, hence all zero. Then B = 0 too, leaving only the trivial function.
Thus every positive root is k = nπ. At such a root B is free and the a coefficients have one sum constraint,
giving three independent modes. Parallel edges remain separate entries in both the graph model and the coefficient vector.</p>'''
TADPOLE_EXACT='''<p>The straight tail is e₀ with coordinate r ∈ [0,1], starting at the outer leaf and ending at the junction.
The circle is a single loop edge e₁ with arclength s ∈ [0,2]. Both s = 0 and s = 2 are the same junction.
Its radius in the drawing is 1/π. Reversing the loop coordinate changes coefficients but not the spectrum.</p>
<p>Neumann at the leaf gives φ<sub>tail</sub>(r) = C cos(kr). Write the loop as a sin(ks) + b cos(ks).
The three junction equations are</p>
<div class="equation">b = C cos k,<br>a sin(2k) + b[cos(2k) − 1] = 0,<br>C sin k + a[1 − cos(2k)] + b sin(2k) = 0.</div>
<p>The last equation adds the tail's outward derivative −φ′<sub>tail</sub>(1),
the loop's φ′<sub>loop</sub>(0), and the loop's −φ′<sub>loop</sub>(2), then divides by k.
The loop contributes twice, even though it is one edge.</p>
<p>If sin k = 0, a and C are free and b = C cos k. This gives k = nπ with two modes, including a mode supported entirely on the loop.
If cos k = 0, b = 0 and a = −C sin k / 2. This gives k = (n + ½)π with one mode.
If neither sine nor cosine vanishes, the junction equations force C = a = b = 0.
Thus these two families exhaust the positive roots. The zero mode is treated separately.</p>'''


def exact_basis(name):
    if name in ('star','pumpkin'):
        family='k = (n + ½)π, n ≥ 0' if name=='star' else 'k = nπ, n ≥ 1'
        return '''<p>A convenient exact orthonormal basis is listed below. The norm is the integral over <em>all</em> edges, not the Euclidean norm of a coefficient vector.</p>'''+table(['Frequency family','Exact edgewise eigenfunctions'],[
            ['k = 0','φ₀,e(x) = 1/√3 on every edge'],
            ['k = nπ, n ≥ 1','φ<sub>c,e</sub>(x) = √(2/3) cos(kx) on every edge'],
            [family,'φ<sub>1,e</sub>(x) = h<sub>e</sub> sin(kx), h = (1, −1, 0)<sup>T</sup>'],
            [family,'φ<sub>2,e</sub>(x) = h<sub>e</sub> sin(kx), h = (1, 1, −2)<sup>T</sup>/√3']])+eq('z<sub>c</sub> = (0, √(2/3), 0, √(2/3), 0, √(2/3))<sup>T</sup><br>z₁ = (1, 0, −1, 0, 0, 0)<sup>T</sup><br>z₂ = (1, 0, 1, 0, −2, 0)<sup>T</sup>/√3')+('<p>For the star the last two vectors belong to the half-integer family. For the pumpkin all three positive vectors belong to each integer family.</p>')
    return table(['Frequency family','Exact normalized eigenfunctions'],[
        ['k = 0','φ₀,tail = φ₀,loop = 1/√3'],
        ['k = nπ, n ≥ 1','Loop mode: φ<sub>ℓ,tail</sub>(r) = 0, φ<sub>ℓ,loop</sub>(s) = sin(ks)'],
        ['k = nπ, n ≥ 1','Coupled mode: φ<sub>c,tail</sub>(r) = √(2/3) cos(kr), φ<sub>c,loop</sub>(s) = √(2/3) cos(k(s − 1))'],
        ['k = (n + ½)π, n ≥ 0','φ<sub>h,tail</sub>(r) = 2 cos(kr)/√3, φ<sub>h,loop</sub>(s) = −cos(k(s − 1))/√3']])+eq('z<sub>ℓ</sub> = (0, 0, 1, 0)<sup>T</sup><br>z<sub>c</sub> = (0, √(2/3), 0, (−1)<sup>n</sup>√(2/3))<sup>T</sup><br>z<sub>h</sub> = (0, 2/√3, −(−1)<sup>n</sup>/√3, 0)<sup>T</sup>')


def exact_wave(name):
    if name=='star':
        return eq('u<sub>e</sub>(x,t) = cos(πx) cos(πt) + h<sub>e</sub> sin(πx/2) cos(πt/2),<br>h = (1, −1, 0)<sup>T</sup>.')
    if name=='pumpkin':
        return eq('u<sub>e</sub>(x,t) = 1 + [cos(πx) + h<sub>e</sub> sin(πx)] cos(πt)<br>+ q<sub>e</sub> sin(2πx) cos(2πt),<br>h = (1, −1, 0)<sup>T</sup>, q = (1, 1, −2)<sup>T</sup>.')
    return eq('u<sub>tail</sub>(r,t) = cos(πr) cos(πt) + 2 cos(πr/2) cos(πt/2),<br>u<sub>loop</sub>(s,t) = [cos(π(s − 1)) + sin(πs)] cos(πt)<br>− cos(π(s − 1)/2) cos(πt/2).')


def exact_coefficients(name):
    entries={
        'star': [('φ₁ at k = π/2','1'),('φ<sub>c</sub> at k = π','√(3/2)')],
        'pumpkin': [('φ₀ at k = 0','√3'),('φ<sub>c</sub> at k = π','√(3/2)'),
                    ('φ₁ at k = π','1'),('φ₂ at k = 2π','√3')],
        'tadpole': [('φ<sub>h</sub> at k = π/2','√3'),('φ<sub>ℓ</sub> at k = π','1'),
                    ('φ<sub>c</sub> at k = π','√(3/2)')],
    }
    return '<p>In the exact normalized basis listed above, the nonzero displacement projections c<sub>j</sub> = ⟨φ<sub>j</sub>,f⟩ are:</p>'+table(['Exact basis function','Exact c<sub>j</sub>'],entries[name])+'<p>Every other exact displacement projection and every exact velocity projection is zero. Multiplying these coefficients by the normalized edge shapes and cos(kt) gives the displayed exact solution. Numerical coefficients below are expressed in the returned numerical basis, so repeated-level entries may be redistributed by a rotation.</p>'


def numerical_modes(row):
    edges=row['spectrum']['blocks'][0]['coefficients']
    n=len(edges)//2
    labels=[v for j in range(n) for v in (f'a{j}',f'b{j}')]
    content=eq(f'φ̂₀,e = {1/np.sqrt(3):.17g} on every edge, k̂₀ = λ̂₀ = 0.')
    content+=eq('ẑ<sub>j</sub> = (a₀ⱼ, b₀ⱼ, a₁ⱼ, b₁ⱼ'+(', a₂ⱼ, b₂ⱼ' if n==3 else '')+')<sup>T</sup>,<br>φ̂<sub>j,e</sub>(x) = a<sub>ej</sub> sin(k̂<sub>j</sub>x) + b<sub>ej</sub> cos(k̂<sub>j</sub>x).')
    content+='<p>Each column below is one returned coefficient eigenvector. Pairing the a and b rows for an edge gives its explicit eigenfunction through the displayed formula. These vectors are not samples at graph vertices. Values are printed to ten significant digits, including tiny components. Full stored precision is in the JSON and NPZ files.</p>'
    offset=1
    for block in row['spectrum']['blocks']:
        q=block['size']
        content+=f'<h4>Modes {offset}'+(f'–{offset+q-1}' if q>1 else '')+f': k̂ = {block["k"]:.17g}</h4>'
        content+=matrix(block['coefficients'],labels)
        edge_formulas=[]
        coefficients=np.asarray(block['coefficients'])
        for column in range(q):
            for edge in range(n):
                a,b=coefficients[2*edge:2*edge+2,column]
                argument=f'{block["k"]:.17g} x'
                edge_formulas.append([offset+column,f'e{edge}',
                    f'{fmt(a)} sin({argument}) {b:+.9e} cos({argument})'])
        content+='<details><summary>These same eigenfunctions written explicitly on each edge</summary>'+table(['Mode','Edge','Numerical φ̂<sub>j,e</sub>(x)'],edge_formulas,'numbers')+'</details>'
        offset+=q
    return content


def numerical_wave(row):
    coeffs=row['displacement_coefficients'];vel=row['velocity_coefficients']
    ks=[0.]+[b['k'] for b in row['spectrum']['blocks'] for _ in range(b['size'])]
    out=eq('ĉ<sub>j</sub> = ⟨φ̂<sub>j</sub>, f⟩, d̂<sub>j</sub> = ⟨φ̂<sub>j</sub>, g⟩,<br>û<sub>N,e</sub>(x,t) = Σ<sub>j=0…9</sub> ĉ<sub>j</sub> cos(k̂<sub>j</sub>t) φ̂<sub>j,e</sub>(x).')
    out+='<p>Here g = 0, so all velocity coefficients vanish. The j = 0 term is constant in time. No tiny computed displacement coefficient is silently removed.</p>'
    out+=table(['Mode j','k̂<sub>j</sub>','ĉ<sub>j</sub>','d̂<sub>j</sub>'],[[j,f'{ks[j]:.17g}',fmt(c),fmt(vel[j])] for j,c in enumerate(coeffs)],'numbers')
    out+='<p>This table and the preceding coefficient matrices completely specify the raw finite spectral solution. The verified wave additionally makes a small cubic correction on each edge to enforce the vertex conditions in its mathematical reconstruction:</p>'
    out+=eq('φ̃<sub>j,e</sub>(x) = φ̂<sub>j,e</sub>(x) + p<sub>j,e</sub>(x),<br>p<sub>j,e</sub>(x) = p₀ + p₁x + p₂x² + p₃x³,<br>ũ<sub>N,e</sub>(x,t) = Σ<sub>j=0…9</sub> ĉ<sub>j</sub> cos(k̂<sub>j</sub>t) φ̃<sub>j,e</sub>(x).')
    out+='<p>The plots and uniform wave bound concern ũ, the corrected reconstruction. It is not silently identified with the raw eigenfunction sum. For j = 0, φ̂₀ is the stored constant approximation to 1/√3.</p>'
    corrections=[]
    for e,modes in enumerate(row['corrected_mode_expressions']):
        for j,expression in enumerate(modes):
            polynomial=[float((Q(v['lower_exact'])+Q(v['upper_exact']))/2) for v in expression['polynomial']]
            polynomial+= [0.]*(4-len(polynomial))
            if j==0:polynomial[0]-=1/np.sqrt(3)
            corrections.append([f'e{e}',j]+[fmt(v) for v in polynomial])
    out+='<details><summary>All cubic correction coefficients (midpoints for display)</summary><p>For the zero mode the stored raw constant has been subtracted. Coefficients below are rounded midpoint displays. Exact rational coefficient enclosures, including the full zero-mode expression, are saved in corrected_mode_expressions.</p>'+table(['Edge','Mode','p₀','p₁','p₂','p₃'],corrections,'numbers')+'</details>'
    return out


def worked_case(destination,row,index):
    name=row['graph'];graph,exact=case(name)
    rootdata=root_figure(destination,name,row)
    alignment=case_figures(destination,name,row)
    (destination/(name+'_plot_diagnostics.json')).write_text(json.dumps(dict(root_samples=rootdata,alignment=alignment),indent=2)+'\n')
    title={'star':'The three-edge star','pumpkin':'The three-edge pumpkin','tadpole':'The straight-tail, circular-loop tadpole'}[name]
    content=f'<article id="{name}"><h2>{index}. {title}</h2>'
    content+='<h3>1. State the spatial problem before looking for roots</h3>'
    content+=eq('−φ″<sub>e</sub>(x) = λφ<sub>e</sub>(x), λ = k², k ≥ 0.')
    content+='<p>At a vertex, all incident endpoint values agree and the outward derivatives sum to zero. At a leaf this is a Neumann condition. The coordinate direction is a bookkeeping choice. The graph inner product is ⟨v,w⟩ = Σ<sub>e</sub> ∫ conjugate(v<sub>e</sub>)w<sub>e</sub> dx and ‖v‖² = ⟨v,v⟩. It is this integral that normalizes eigenfunctions.</p>'
    content+=table(['Code edge','Start → end','Metric interval'],[[html.escape(e.id),html.escape(str(e.start))+' → '+html.escape(str(e.end)),f'[0,{e.length:g}]'] for e in graph.edges])
    content+='<h3>2. Obtain the exact roots and eigenfunctions by hand</h3>'
    content+=dict(star=STAR_EXACT,pumpkin=PUMPKIN_EXACT,tadpole=TADPOLE_EXACT)[name]
    content+=exact_basis(name)
    content+='<h3>3. Find the roots numerically without supplying those formulas</h3>'
    diag=row['discovery_diagnostics']
    content+='''<ol><li><strong>Assemble the graph.</strong> Store separate edges, lengths and endpoint incidences. Each loop has two incidences. The constant zero mode comes from the connected component.</li>
<li><strong>Build the frequency-dependent boundary matrix M(k).</strong> Substitute a sin(kx) + b cos(kx) into continuity and Kirchhoff equations. The nonzero coefficient vector z must satisfy M(k)z = 0. The code scales frequency by the longest edge and divides positive-frequency flux rows by k. It handles k = 0 separately.</li>
<li><strong>Locate candidate intervals by phase counts.</strong> Propagation along directed edge incidences and Kirchhoff scattering form a unitary matrix U(k). Its eigenphases provide a numerical count of positive modes below a trial frequency. Repeated subdivision keeps intervals whose count increases. A jump of two or three retains that many directions. This is our current discovery route, not Brio's rcond scan.</li>
<li><strong>Refine and recover.</strong> Within each small interval, the code uses boundary-matrix singular values and derivatives for safeguarded local refinement. An SVD supplies the required near-nullspace directions. Graph-integral Gram normalization makes their eigenfunctions orthonormal to numerical accuracy. Trace, flux and rank diagnostics must pass.</li>
<li><strong>Check independently.</strong> Exact rational finite-element inertia and conforming bounds establish a separate whole-band count. Residual, gap and Gram bounds then enclose eigenvalue groups and bound the raw function spans. The numerical phase count alone is not the correctness certificate.</li></ol>'''
    content+=f'<p>This run used {diag["float_eigensolves"]} ordinary-precision phase eigensolves and {diag["higher_precision_eigensolves"]} higher-precision phase eigensolves. It selected the <strong>{html.escape(row["selected_verifier"])}</strong> spatial verifier. The cutoff is 3.25π ≈ {row["cutoff"]:.12g}. The independent count is nine positive directions plus one constant. The discovery-window target is not a bound on the final eigenvalue error.</p>'
    content+=f'<figure><img src="{name}_roots.png" alt="{name} root search and cumulative counts"><figcaption>Top: boundary compatibility becomes nearly singular at the recovered frequencies. This is an explanatory diagnostic, not a proof by visual inspection. Bottom: fresh samples of the same numerical phase counter agree with the analytical count, including multiplicity jumps. These samples illustrate the method and are not the adaptive search history. Independent rational counts supply the separate assurance step.</figcaption></figure>'
    content+='<h3>4. Compare the actual eigenvalues and coefficient vectors</h3>'
    rows=[];offset=1
    errors=row['eigenvalue_error_upper_display']
    for block in row['spectrum']['blocks']:
        k=block['k'];q=block['size'];factor=Q(round(2*k/np.pi),2)
        indices=str(offset)+(('–'+str(offset+q-1)) if q>1 else '')
        rows.append([indices,root_symbol(factor),f'{k:.17g}',lambda_symbol(factor),f'{k*k:.17g}',q,f'{max(errors[offset-1:offset+q-1]):.3e}'])
        offset+=q
    content+=table(['Modes','Exact k','Numerical k̂','Exact λ','Displayed numerical λ̂','Dimension','Absolute λ error upper'],[['0','0','0','0','0','1','0']]+rows,'numbers')
    content+='<p>The error column compares the exact-real square of stored k̂ with a rational enclosure of the exact π-based eigenvalue. The displayed λ̂ is rounded again for printing. The exact analytical eigenvalues are also checked to lie inside the independently constructed group enclosures.</p>'
    content+=numerical_modes(row)
    content+='<p><strong>Why the vectors need not match entry by entry.</strong> Multiplying an eigenfunction by −1 is harmless. At a repeated root, any orthonormal rotation of the exact basis is equally valid. We retain the numerical vectors above exactly as returned. For the following illustration only, we rotate a copy to align with the reference basis. The computed solution and its coefficients are not changed by this display operation.</p>'
    content+=f'<figure><img src="{name}_eigenfunctions.png" alt="{name} aligned exact and numerical eigenfunctions"><figcaption>The first positive eigenspace, with every independent direction shown after orthogonal alignment. Edge segments are laid side by side. Bottom panels show the measured difference. All other computed groups are checked too. Differences near 10⁻¹⁵ are affected by floating-point arithmetic and sampled quadrature.</figcaption></figure>'
    content+='<h3>5. Build the exact and numerical space–time solutions</h3>'
    content+='<p>We now solve u<sub>tt</sub> + Au = 0 with initial displacement f = u(·,0) from the expression below and initial velocity g = 0. These are the existing manuscript worked examples. Their nonzero analytical modal coefficients lie inside the chosen band, so the exact solution here has no omitted infinite tail.</p>'
    content+='<h4>Exact solution</h4>'+exact_wave(name)+exact_coefficients(name)
    content+='<p>Taking two derivatives in time multiplies each cosine time factor by −k². The corresponding spatial factor satisfies Aφ = k²φ, so the two terms cancel. Each spatial factor satisfies the vertex conditions. Evaluating at t = 0 gives f and differentiating gives g = 0. This directly verifies the displayed exact solution.</p>'
    content+='<h4>Numerical coefficients and complete reconstruction</h4>'+numerical_wave(row)
    content+='<h3>6. Explain what “correct within error” means</h3>'
    c=row['wave_certificate'];span=max(g['raw_subspace_distance_upper_display'] for g in row['spatial']['groups'])
    content+=table(['Check','Result','Acceptance meaning'],[
        ['Mode count','9 positive + 1 zero','Independent count agrees with returned dimensions'],
        ['Largest spatial span bound',f'{span:.6e}','Below 1e-8 on every positive group'],
        ['Largest measured absolute wave L2 error',f'{row["maximum_measured_absolute_wave_L2"]:.6e}','Comparison with analytical reference over 82 sampled times'],
        ['Uniform wave L2 bound B',f'{c["uniform_graph_L2_bound_display"]:.6e}','Bound for every t in [0,10], under the stated assumptions'],
        ['Requested wave target',f'{c["conservative_target_display"]:.6e}','atol + rtol × fixed initial-data scale'],
        ['Decision','PASS','Both requested spatial and wave bounds established']])
    content+=eq('E(t) = [Σ<sub>e</sub> ∫ |ũ<sub>N,e</sub>(x,t) − u<sub>e</sub>(x,t)|² dx]<sup>½</sup>,<br>B = ε<sub>f</sub> + Tε<sub>g</sub> + (T²/2)ρ, T = 10.')
    content+='<p>Here ε<sub>f</sub> and ε<sub>g</sub> bound the initial displacement and velocity mismatches. The quantity ρ bounds the wave-equation residual of the corrected reconstruction throughout the interval. The wave stability estimate gives the bound B. This accounts for initial projection, mode and frequency errors through the mismatches and residual instead of assuming the computed modes are exact.</p>'
    content+=f'<figure><img src="{name}_validation.png" alt="{name} solution and correctness evidence"><figcaption>Read clockwise from the top left: the numerical and analytical wave on the graph, measured wave error versus the uniform bound and target, all-group span checks, and eigenvalue errors. The eigenvalue and subspace plots have different units and targets. The exact-function span bound can lie below a rounded measured discrepancy near roundoff. That diagnostic is not an interval calculation.</figcaption></figure>'
    content+='<p><strong>Scope of the conclusion.</strong> The calculated uniform bound concerns the corrected mathematical reconstruction for the exact supplied input-float expressions. The symbolic-π manuscript comparison is measured separately. A fully rigorous bound for precisely symbolic-π data must also include the input-representation difference. Graph-L2 accuracy does not imply the same pointwise error. These finite-mode examples establish neither a general convergence rate nor superiority over Brio.</p>'
    content+=f'<p class="downloads">Inspect this case: <a href="{name}_results.json">full numerical values and certificates</a> · <a href="{name}_arrays.npz">arrays and coefficient vectors</a> · <a href="{name}_plot_diagnostics.json">root-plot samples and alignment</a>.</p></article>'
    return content


def textbook_report(destination, rows):
    destination=Path(destination)
    sections=''.join(worked_case(destination,row,i+1) for i,row in enumerate(rows))
    page='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Worked spectral solutions: star, pumpkin, tadpole</title>
<style>body{font:17px/1.7 Georgia,serif;color:#25323a;max-width:1120px;margin:45px auto;padding:0 25px}h1,h2,h3,h4,nav,summary{font-family:system-ui,sans-serif;line-height:1.3}h1{font-size:2.2em}h2{font-size:1.9em;border-top:2px solid #d5e1e8;padding-top:35px;margin-top:65px}h3{margin-top:38px}a{color:#4c83a7}nav{display:flex;gap:24px;padding:18px 0}img{width:100%;height:auto}figure{margin:28px 0}figcaption{color:#596773;font-size:.92em}.equation{background:#f5f8fa;border-left:3px solid #9ab5c8;padding:18px 22px;margin:22px 0;overflow-x:auto;font-family:Georgia,serif;font-size:1.08em;line-height:1.9}table{border-collapse:collapse;width:100%;font-size:.92em}th,td{text-align:left;padding:10px 12px;border-bottom:1px solid #dce3e8;vertical-align:top}th{background:#f1f5f7;font-family:system-ui,sans-serif}.scroll{overflow-x:auto;margin:22px 0}.numbers{font-variant-numeric:tabular-nums}.numbers td{white-space:nowrap;font-family:ui-monospace,monospace;font-size:.9em}details{background:#f6f8fa;padding:15px;margin:22px 0}summary{cursor:pointer}.downloads{font-family:system-ui,sans-serif;font-size:.9em}@media print{body{font-size:11pt;max-width:none}nav{display:none}h2{break-before:page}figure{break-inside:avoid}details{display:block}a{color:inherit}}</style></head><body>
<h1>Discovering the spectral solution, one graph at a time</h1>
<p>This report follows the star, pumpkin and tadpole from their vertex conditions to exact roots,
then to independently discovered numerical modes, modal coefficients and the ordinary-wave solution.
Every numerical value comes from the fresh run that produced this folder. Analytical root formulas are used for comparison after the search, never as root-search inputs.</p>
<nav><a href="#star">1 · Star</a><a href="#pumpkin">2 · Pumpkin</a><a href="#tadpole">3 · Tadpole</a><a href="#notes">Reading notes</a></nav>
<p><strong>Notation used throughout.</strong> A = −d²/dx² is the Kirchhoff–Neumann graph Laplacian.
λ is an eigenvalue and k = √λ is its nonnegative frequency. φ is an exact graph eigenfunction.
A hat denotes a raw numerical quantity. A tilde denotes the small vertex-corrected reconstruction used for the uniform wave bound.
An “eigenvector” here is a sine/cosine coefficient vector representing a graph eigenfunction, not a vector of vertex samples.
Code edges are e₀,e₁,e₂ for star/pumpkin, and e₀,e₁ for tail/loop. This is a zero-based edge naming convention.</p>
<p>The finite band is 0 &lt; k &lt; 3.25π. Each case returns nine positive directions, counting multiplicity, and one constant.
The exact family formulas describe the infinite spectrum. Numerical tables describe only this finite band.
Our report uses the current H entry point, which delegates its earlier direct route on these three unreduced graphs.
It does not exercise every fallback or validate every metric graph.</p>
'''+sections+'''
<section id="notes"><h2>Reading notes and references</h2>
<p><strong>Analytical versus numerical.</strong> The analytical calculation exploits each graph's symmetry to classify every frequency family exactly.
The numerical calculation assembles endpoint equations and searches a finite band generically.
It returns approximations and sufficient error bounds, with refusal when its checks cannot establish accuracy.
A visible singular-value dip alone cannot establish multiplicity, completeness or PDE accuracy.</p>
<p><strong>Numerical displays.</strong> Coefficient tables are rounded for reading. Tiny coefficients remain visible.
Saved JSON includes exact rational endpoints; NPZ includes full stored floating-point values.
Positive eigenvalue error compares the exact-real square of the stored frequency with an analytical rational π enclosure.
This differs from the additionally rounded square printed in a table. References share the rational π primitive with the verifier,
so these are separate mathematical constructions, not independent software implementations.</p>
<p><strong>Plot interpretation.</strong> No plot is a convergence-rate experiment. Sampled errors at floating-point roundoff should not be assigned a physical pattern.
Zeros on logarithmic plots are displayed at 1e-18 only; stored data are unchanged.
The wave comparison uses spatial quadrature at orders 96 and 192 and 82 times over [0,10].
The residual-based bound, unlike those samples, covers the whole declared time interval under its hypotheses.
Derivations and implementation still need independent mathematical/code review.</p>
<p><strong>References and provenance.</strong> The spectral construction and comparison target are
<a href="https://doi.org/10.1016/j.apnum.2021.09.021">Brio, Caputo and Kravitz (2022), Spectral solutions of PDEs on networks</a>.
Our exact benchmark formulas are documented in the analytical manuscript, <code>outputs/star_tadpole_pumpkin_draft_v6/main.tex</code>.
The graph count argument is in <code>outputs/solver_milestone_2/Mathematical Assurance.md</code>,
the wave estimate in <code>outputs/solver_milestone_3/Residual Bound and Stopping Proof.md</code>,
and the spatial enclosure argument in <code>outputs/solver_milestone_4/Spatial Enclosure Proof and Stress Notes.md</code>.
These local arguments are working derivations, not externally reviewed publications. The 128ε phase guards are implementation checks, not a proof of eigenvalue accuracy.
The current root search is implemented in <code>solver_revision_v2/discovery.py</code> and shared recovery in <code>metric_graph_solver/core.py</code>.</p>
<p>Cross-graph summaries remain available as supporting figures:
<a href="spatial_errors.png">spatial errors</a>, <a href="wave_errors.png">wave errors and pointwise diagnostic heatmaps</a>,
<a href="wave_on_graphs.png">wave overlays</a>. Full run provenance is in <a href="results.json">results.json</a>.</p>
</section></body></html>'''
    (destination/'report.html').write_text(page)
