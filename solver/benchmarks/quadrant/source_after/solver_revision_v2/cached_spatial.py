"""Count- and gap-based enclosures for conforming spatial spectral subspaces.

These bounds concern Hermite-corrected functions, not Euclidean coefficient
vectors. Close levels can be grouped without asserting exact degeneracy.
"""
from fractions import Fraction as F
import math

from metric_graph_solver.core import ResolutionError
from metric_graph_solver.coverage import certify_band_count
from metric_graph_solver.validated import Integrals,Interval,Expression,_lift,rational,sqrt_lower,sqrt_upper


def certify_spatial(spectrum,cluster_gap=1e-5,coverage_options=None,integral_options=None,vertex_policy='length_aware',count_provider=None,stop_raw_target=None):
    """Enclose exact group eigenvalues and bound largest principal-angle sine.

    A count must establish the group dimension. For centre mu and outside gap d,
    g is a Gram lower bound and r² a residual Frobenius upper bound. If
    r² < d²*g, sin(theta_max) <= r/(d*sqrt(g)). Projecting the computed span
    gives a full-rank basis of the exact group, bounding every group eigenvalue
    by |lambda-mu| <= r/sqrt(g-r²/d²). See milestone-4 proof.
    """
    if not math.isfinite(cluster_gap) or cluster_gap<0:
        raise ValueError("Cluster grouping gap must be nonnegative")
    provider=count_provider if count_provider is not None else certify_band_count
    graph=spectrum.graph
    whole_band=provider(graph,spectrum.cutoff,**(coverage_options or {})).report()
    if whole_band['positive_count']!=sum(block.size for block in spectrum.blocks) or whole_band['positive_count']!=spectrum.count_estimate:
        raise ResolutionError("Independent whole-band count disagrees with supplied spatial modes")
    engine=Integrals(**(integral_options or {}))
    frequencies,modes,residual,targets=_lift(spectrum,engine,vertex_policy)
    offset=len(graph.components)
    grouped=[]
    for block in spectrum.blocks:
        indices=list(range(offset,offset+block.size))
        if grouped and (block.window[0]-grouped[-1]['end'])*graph.scale<=cluster_gap:
            grouped[-1]['indices'].extend(indices)
            grouped[-1]['end']=block.window[1]
        else:
            grouped.append(dict(indices=indices,start=block.window[0],end=block.window[1]))
        offset+=block.size
    boundaries=[0.]+[(a['end']+b['start'])/2 for a,b in zip(grouped,grouped[1:])]+[spectrum.cutoff]
    certificates={0.:dict(positive_count=0,status='known absence of positive eigenvalues below zero')}
    certificates[spectrum.cutoff]=whole_band

    def count(boundary):
        if boundary not in certificates:
            certificates[boundary]=provider(graph,boundary,**(coverage_options or {})).report()
        return certificates[boundary]['positive_count']

    def square_norm(fields):
        value=sum((f.norm_squared(rational(e.length),engine) for f,e in zip(fields,graph.edges)),Interval.point(0))
        if value.hi<0:
            raise ResolutionError("Inconsistent norm enclosure in spatial verification")
        return value

    def gram_lower(shapes):
        q=len(shapes)
        diagonal=[square_norm(shape) for shape in shapes]
        gram=[[None for j in range(q)] for i in range(q)]
        for i in range(q):
            gram[i][i]=diagonal[i]
            for j in range(i):
                plus=square_norm([x+y for x,y in zip(shapes[i],shapes[j])])
                gram[i][j]=gram[j][i]=(plus-diagonal[i]-diagonal[j])/2
        return min(gram[i][i].lo-sum(max(abs(gram[i][j].lo),abs(gram[i][j].hi)) for j in range(q) if i!=j)
                   for i in range(q))

    results=[]
    for index,group in enumerate(grouped):
        indices=group['indices'];q=len(indices)
        a,b=map(rational,boundaries[index:index+2])
        row=dict(mode_indices=indices,dimension=q,frequency_group_boundary_exact=[str(a),str(b)])
        try:
            if count(float(b))-count(float(a))!=q:
                raise ResolutionError("Independent group count disagrees with computed dimension")
            mu=sum((frequencies[i]**2 for i in indices),F(0))/q
            delta=min(mu-a*a,b*b-mu)
            if delta<=0:
                raise ResolutionError("Group centre lacks a positive outside spectral gap")
            shapes=[[edge_modes[i] for edge_modes in modes] for i in indices]
            lower=gram_lower(shapes)
            if lower<=0:
                raise ResolutionError("Conforming group Gram matrix lacks an established positive lower bound")
            residual_squared=F(0)
            for local,i in enumerate(indices):
                fields=[edge_residual[i]+edge_modes[i].scaled(frequencies[i]**2-mu)
                        for edge_residual,edge_modes in zip(residual,modes)]
                residual_squared+=max(F(0),square_norm(fields).hi)
            eta_squared=residual_squared/(delta*delta*lower)
            projected_lower=lower-residual_squared/(delta*delta)
            if eta_squared>=1 or projected_lower<=0:
                raise ResolutionError("Residual/gap bound cannot establish a full-rank exact-group projection")
            radius=sqrt_upper(residual_squared/projected_lower)
            lo,hi=max(a*a,mu-radius),min(b*b,mu+radius)
            if lo>hi:
                raise ResolutionError("Inconsistent group eigenvalue enclosure")
            # Transfer the certified corrected-space result back to raw modes.
            # No operator residual theorem is applied to nonconforming raw modes.
            raw_shapes=[[Expression(terms=[(kind,k,a) for (kind,k),a in shape.terms.items()])
                         for shape in fields] for fields in shapes]
            raw_lower=gram_lower(raw_shapes)
            correction_squared=sum((max(F(0),square_norm([Expression(shape.polynomial) for shape in fields]).hi)
                                    for fields in shapes),F(0))
            raw_distance=None
            if raw_lower>0 and sqrt_lower(raw_lower)>0:
                raw_distance=(sqrt_upper(residual_squared)/delta+sqrt_upper(correction_squared))/sqrt_lower(raw_lower)
            row.update(status='spatial_group_enclosed',
                eigenvalue_enclosure_exact=[str(lo),str(hi)],
                frequency_enclosure_exact=[str(sqrt_lower(lo)),str(sqrt_upper(hi))],
                frequency_enclosure_display=[float(sqrt_lower(lo)),float(sqrt_upper(hi))],
                largest_principal_angle_sine_upper_exact=str(sqrt_upper(eta_squared)),
                largest_principal_angle_sine_upper_display=float(sqrt_upper(eta_squared)),
                gram_lower_exact=str(lower),residual_frobenius_squared_upper_exact=str(residual_squared),
                outside_gap_lower_exact=str(delta),centre_eigenvalue_exact=str(mu),
                eigenvalue_radius_upper_exact=str(radius),
                raw_mode_gram_lower_exact=str(raw_lower),
                correction_frobenius_squared_upper_exact=str(correction_squared),
                raw_subspace_distance_upper_exact=str(min(F(1),raw_distance)) if raw_distance is not None else None,
                raw_subspace_distance_upper_display=float(min(F(1),raw_distance)) if raw_distance is not None else None,
                raw_subspace_nontrivial_bound=raw_distance is not None and raw_distance<1,
                interpretation='all exact eigenvalues in this counted group enclosed; exact degeneracy not asserted')
        except ResolutionError as exc:
            row.update(status='unresolved',reason=str(exc))
        results.append(row)
        if stop_raw_target is not None and (row['status']!='spatial_group_enclosed'
            or not row.get('raw_subspace_nontrivial_bound',False)
            or F(row['raw_subspace_distance_upper_exact'])>F(stop_raw_target)):
            raise DirectBoundInsufficient(row,len(grouped),len(results))
    return dict(status='all_spatial_groups_enclosed' if all(g['status']=='spatial_group_enclosed' for g in results) else 'some_spatial_groups_unresolved',
                groups=results,zero_modes=len(graph.components),
                zero_mode_subspace='exact component-constant span; stored normalization factors are floating approximations',
                all_raw_subspaces_nontrivially_bounded=all(g.get('raw_subspace_nontrivial_bound',False) for g in results),
                representation='corrected-space enclosure plus L2 correction transfer to raw numerical mode spans',
                coverage_boundaries=[dict(boundary=k,certificate=v) for k,v in sorted(certificates.items())],
                vertex_targets=targets,
                vertex_policy=vertex_policy,
                limits='exact specified input-float graph; independent proof/code review still required; no exact multiplicity claim')


class DirectBoundInsufficient(ResolutionError):
    """One failed conjunct suffices to stop an insufficient direct route."""
    def __init__(self,group,total,checked):
        super().__init__('Direct route cannot meet all-group target; remaining groups not evaluated')
        self.diagnostic=dict(status='direct_route_insufficient',last_group=group,
            total_groups=total,checked_groups=checked,remaining_groups_not_evaluated=total-checked,
            accepted=False)
