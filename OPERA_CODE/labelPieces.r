###########################################################################
# labelPieces.r
#
# A rough manual category for every piece, read off the track names:
#
#   instrumental   overture, prelude, entr'acte, ballet, march
#   recitative     recitative or spoken dialogue
#   solo           one singer: aria, cavatina, monologue, ...
#   duet           two singers
#   ensemble       three or more singers, no chorus
#   chorus         chorus without named soloists
#   soli+chorus    soloists with chorus: finales, big scenes
#
# The label comes from one of three sources, recorded in the column source:
#
#   keyword   a word in the track name such as "Aria", "Duetto", "Coro"
#   cast      the list of characters at the end of the track name; a list
#             that was cut off by the file name length gives a lower bound
#             on the number of singers and is marked "cast (truncated)"
#   hand      pieceLabels_hand.csv, which has one row per piece that the
#             track name does not settle.  A row there always wins.
#
# Run again after procOperas.r when operas are added.  Pieces that no rule
# covers get the label NA and are listed, so that they can be added to
# pieceLabels_hand.csv (columns opera, file, label; the rest is ignored).
#
#   Rscript labelPieces.r      # writes pieceLabels.csv
###########################################################################

pieceLabelSet = c( "instrumental", "recitative", "solo", "duet", "ensemble",
                   "chorus", "soli+chorus" )

# keyword rules, in the order in which ties at the same position are broken
pieceKeywords = list(
  instrumental = paste0( "Ouvert|Overt|Sinfonia|Prelud|Prélude|Vorspiel|Entr.?acte|",
                         "Intermezzo|Ballet|Ballabile|Danza|Marcia|Marche|Orchestra|",
                         "Venusberg Music|Hirtenreigen|Interlude|Zwischenspiel|Trauermarsch" ),
  recitative   = "Recit|Récit|Dialog",
  duet         = "Duett|Duo\\b|Duet\\b|\\bet duo\\b",
  ensemble     = "Terzett|Trio\\b|Quartet|Quatuor|Quintet|Quintuor|Sestett|Sextet|Sextuor|Settimino|Madrigal|\\bet trio\\b",
  chorus       = "Coro\\b|Chorus|Chor\\b|(?i:ch\u0153ur)",
  solo         = "Aria\\b|Arietta|Cavatina|Romanza|Romance|Canzon|Rond[oò]|Couplets|Ballata|Air\\b|Sérénade|Song\\b|\\bet air\\b",
  `soli+chorus`= "Final|Introduzione"
)

# parts of a track name that are neither a description nor a cast
.cleanTitle <- function( tt ){
  tt = gsub( "\\((Live[^)]*|The Barber of Seville|Ferrara Finale|Vienna Version)\\)?", "", tt );
  tt = gsub( "Mélodrame in two Acts|Venezia Finale|Paris version|Quattro Pezzi Sacri", "", tt );
  tt
}

# label from the keywords.  Text inside quotation marks is the sung text
# and is skipped, and so is a cast in the trailing parenthesis.  A vocal
# form beats "instrumental" and "recitative", so that "Recitativo e
# Cavatina" is a solo and "Marche et choeur" a chorus; among the vocal
# forms the one named first decides.  A recitative or dialogue that is
# only announced after a dash follows the main number and is ignored.
.keywordLabel <- function( tt, drop.cast=FALSE ){
  desc = gsub( "＂[^＂]*(＂|$)", " ", tt );
  if( drop.cast ) desc = sub( "\\([^()]*\\)?\\s*(\\.\\.\\.)?\\s*$", "", desc );
  pos  = sapply( pieceKeywords, function(rx) regexpr( rx, desc, perl=TRUE ) );
  pos[pos<0] = Inf;
  dash = regexpr( "\\s–\\s", desc );
  if( dash>0 && pos["recitative"]>dash ) pos["recitative"] = Inf;
  voc  = setdiff( names(pos), c("instrumental","recitative") );
  if( any( is.finite(pos[voc]) ) ) return( voc[ which.min(pos[voc]) ] );
  if( all( is.infinite(pos) ) ) return(NA_character_);
  names(pos)[ which.min(pos) ]
}

# label from the cast in the trailing parenthesis
.castLabel <- function( tt ){
  out = c( label=NA_character_, source=NA_character_ );
  k   = regexpr( "\\([^()]*\\)?\\s*(\\.\\.\\.)?\\s*$", tt );
  if( k<0 ) return(out);
  trunc = grepl( "\\.\\.\\.\\s*$", tt );
  p   = substring( tt, k+1 );
  p   = sub( "\\)\\s*$", "", sub( "\\.\\.\\.\\s*$", "", p ) );
  tok = trimws( unlist( strsplit( p, "[,⧸]" ) ) );
  tok = tok[ nchar(tok)>0 ];
  if( length(tok)==0 ) return(out);
  # not a cast: numbers, forms, nicknames of the piece
  if( any( grepl( paste0( "^(No\\.|Pt\\.|Recit|Aria|Rondo|Finale|Sinfonia|Sestetto|Orchestra|",
                          "Introduzione|Love Duet|Venusberg|Aragonaise|Intermezzo|Les dragons|",
                          "Ah!|Soprano|Pilgrims)" ), tok ) ) ) return(out);
  tok = sub( "^(Duettino|Duetto|Terzetto|Aria|Coro)\\s+", "", tok );
  cho = grepl( "^(Coro|Chor|Chorus|Chœur|Tutti|All|Die Walküren|Knaben|Ritter|Fate)\\b|companions",
               tok );
  ns  = sum(!cho);
  lab = if( any(cho) ){ if( ns==0 && !trunc ) "chorus" else "soli+chorus" }
        else if( !trunc ){ if( ns==1 ) "solo" else if( ns==2 ) "duet" else "ensemble" }
        else { if( ns==1 ) "duet" else "ensemble" };   # at least ns+1 singers
  c( label=lab, source=if(trunc) "cast (truncated)" else "cast" )
}

labelPieces <- function( manifest="OPERA_DATA/manifest.csv", hand="pieceLabels_hand.csv",
                         out="pieceLabels.csv", verbose=TRUE ){
  mm  = read.csv( manifest, stringsAsFactors=FALSE );
  lab = src = rep( NA_character_, nrow(mm) );
  for( ii in seq_len(nrow(mm)) ){
    tt = .cleanTitle( mm$title[ii] );
    ca = .castLabel(tt);
    kw = .keywordLabel( tt, drop.cast=!is.na(ca[1]) );
    # a stated form of instrumental or recitative beats the cast; otherwise
    # a complete cast beats a keyword, which beats a truncated cast
    if( !is.na(kw) && kw %in% c("instrumental","recitative") ){
      lab[ii] = kw; src[ii] = "keyword";
    } else if( !is.na(ca[1]) && ca[2]=="cast" ){
      lab[ii] = ca[1]; src[ii] = ca[2];
    } else if( !is.na(kw) ){
      lab[ii] = kw; src[ii] = "keyword";
    } else if( !is.na(ca[1]) ){
      lab[ii] = ca[1]; src[ii] = ca[2];
    }
  }
  if( file.exists(hand) ){
    hh = read.csv( hand, stringsAsFactors=FALSE );
    bad = setdiff( hh$label, pieceLabelSet );
    if( length(bad)>0 ) stop( "unknown labels in ", hand, ": ", paste(bad,collapse=", ") );
    idx = match( paste(hh$opera,hh$file), paste(mm$opera,mm$file) );
    if( verbose && any(is.na(idx)) )
      cat( sum(is.na(idx)), "rows of", hand, "match no piece and are ignored\n" );
    ok = !is.na(idx);
    lab[ idx[ok] ] = hh$label[ok];
    src[ idx[ok] ] = "hand";
  }
  res = data.frame( opera=mm$opera, piece=mm$piece, title=mm$title, file=mm$file,
                    label=lab, source=src, stringsAsFactors=FALSE );
  write.csv( res, out, row.names=FALSE );
  if( verbose ){
    cat( nrow(res), "pieces,", sum(is.na(lab)), "without a label ->", out, "\n" );
    print( table( label=factor(lab,pieceLabelSet), source=src, useNA="ifany" ) );
    if( any(is.na(lab)) ){
      cat( "\npieces without a label, by opera:\n" );
      print( table( res$opera[is.na(lab)] ) );
    }
  }
  invisible(res)
}

if( sys.nframe()==0L && !interactive() ) labelPieces()
