# Finite-ring pairwise masking, fixed roster, semi-honest participants.
# Integer residues modulo 2^48 are represented EXACTLY by binary64; pairwise
# additions/subtractions stay below 2^49 (well below the 2^53 integer limit).
# Requires openssl only for the masked version; no insecure RNG fallback.
fm_plain_aggregator <- function() {
  function(values, recipient, tag) fm_sum(values)
}

fm_crypto_require <- function() {
  if (!requireNamespace("openssl",quietly=TRUE))
    stop("Masked aggregation requires the R openssl package. No plaintext fallback.")
}
fm_hex <- function(x) paste(sprintf("%02x",as.integer(x)),collapse="")
fm_protocol <- function(roster, scale=1e8, session=NULL) {
  fm_crypto_require()
  if (length(roster)<2 || anyDuplicated(roster) ||
      any(!grepl("^[A-Za-z0-9_]+$",roster))) stop("Invalid fixed roster.")
  if (length(scale)!=1 || !is.finite(scale) || scale<=0) stop("Invalid encoding scale.")
  if (is.null(session)) session <- fm_hex(openssl::rand_bytes(16))
  if (length(session)!=1 || !grepl("^[A-Za-z0-9_]+$",session)) stop("Invalid session ID.")
  list(roster=roster,scale=scale,session=session,modulus=2^48,
       bound=floor((2^47-1)/length(roster)))
}
fm_context <- function(config,recipient,tag,shape,n) {
  if (length(recipient)!=1 || !recipient %in% c("coordinator",paste0("client_",config$roster)))
    stop("Invalid recipient.")
  if (length(tag)!=1 || !grepl("^[A-Za-z0-9_/.-]+$",tag)) stop("Invalid message tag.")
  paste(config$session,recipient,tag,paste(shape,collapse=","),n,
        format(config$scale,digits=17),sep="|")
}
fm_mask_stream <- function(seed,context,n) {
  if (!is.raw(seed) || length(seed)!=32) stop("A pairwise key must contain 32 secret bytes.")
  # HMAC-SHA256 domain separation; AES-256-CTR expands a message-specific key.
  key <- as.raw(openssl::sha256(charToRaw(paste0("FedMEGA/key/",context)),key=seed))
  iv <- as.raw(openssl::sha256(charToRaw(paste0("FedMEGA/iv/",context)),key=seed))[1:16]
  bytes <- as.integer(openssl::aes_ctr_encrypt(raw(6*n),key=key,iv=iv))
  if (length(bytes)!=6*n) stop("Unexpected stream length.")
  drop(crossprod(256^(0:5),matrix(bytes,nrow=6)))
}

# This object belongs to ONE client. Pair keys must be provisioned over private,
# authenticated channels; neither the coordinator nor its logs receive them.
fm_mask_client <- function(id,config,pair_keys) {
  peers <- setdiff(config$roster,id)
  if (!id %in% config$roster || !setequal(names(pair_keys),peers)) stop("Incomplete peer keys.")
  if (any(!vapply(pair_keys,function(k) is.raw(k)&&length(k)==32,logical(1)))) stop("Invalid peer key.")
  used <- new.env(parent=emptyenv())
  function(value,recipient,tag) {
    if (!is.numeric(value) || length(value)<1 || any(!is.finite(value))) stop("Invalid contribution.")
    shape <- dim(value); n <- length(value)
    context <- fm_context(config,recipient,tag,shape,n)
    # No reusing a message tag even if its shape changes.
    token <- paste(recipient,tag,sep="|")
    if (exists(token,used,inherits=FALSE)) stop("Mask reuse/replay rejected; start a fresh session.")
    assign(token,TRUE,used) # A failed attempt consumes this identifier too.
    encoded <- round(as.numeric(value)*config$scale)
    if (any(!is.finite(encoded)) || any(abs(encoded)>config$bound))
      stop("Fixed-point range exceeded; choose a public lower scale and start a fresh session.")
    residue <- encoded %% config$modulus
    for (peer in peers) {
      mask <- fm_mask_stream(pair_keys[[peer]],context,n)
      sign <- if(match(id,config$roster)<match(peer,config$roster)) 1 else -1
      residue <- (residue+sign*mask) %% config$modulus
    }
    list(sender=id,recipient=recipient,tag=tag,session=config$session,
         scale=config$scale,shape=shape,payload=residue)
  }
}

# Receiver takes ONLY masked messages, not keys or raw contributions.
# Sender identities must be authenticated by the transport before this call.
fm_mask_receiver <- function(config,recipient) {
  used <- new.env(parent=emptyenv())
  function(messages,tag) {
    if (exists(tag,used,inherits=FALSE)) stop("Duplicate aggregate rejected.")
    assign(tag,TRUE,used)
    if (length(messages)!=length(config$roster)) stop("Missing participant: abort; restart with fresh masks.")
    senders <- vapply(messages,function(m) m$sender,character(1))
    if (anyDuplicated(senders) || !setequal(senders,config$roster)) stop("Invalid participant roster.")
    shape <- messages[[1]]$shape; n <- length(messages[[1]]$payload)
    fm_context(config,recipient,tag,shape,n)
    for (m in messages) {
      if (!identical(m$recipient,recipient) || !identical(m$tag,tag) ||
          !identical(m$session,config$session) || !identical(m$scale,config$scale) ||
          !identical(m$shape,shape) || length(m$payload)!=n ||
          any(!is.finite(m$payload)) || any(m$payload!=floor(m$payload)) ||
          any(m$payload<0 | m$payload>=config$modulus)) stop("Message metadata or payload mismatch.")
    }
    total <- rep(0,n)
    for (m in messages) total <- (total+m$payload) %% config$modulus
    total[total>=config$modulus/2] <- total[total>=config$modulus/2]-config$modulus
    result <- total/config$scale
    if (!is.null(shape)) dim(result) <- shape
    result
  }
}

# Executable SAME-PROCESS harness. It exercises real encoding and masking but
# its operator can inspect every key/input. NOT a protected deployment.
fm_masked_aggregator <- function(roster,scale=1e8) {
  config <- fm_protocol(roster,scale)
  keys <- setNames(lapply(roster,function(x) list()),roster)
  for (a in seq_len(length(roster)-1L)) for (b in seq.int(a+1L,length(roster))) {
    secret <- openssl::rand_bytes(32)
    keys[[a]][[roster[b]]] <- secret
    keys[[b]][[roster[a]]] <- secret
  }
  clients <- setNames(lapply(roster,function(id) fm_mask_client(id,config,keys[[id]])),roster)
  recipients <- c("coordinator",paste0("client_",roster))
  receivers <- setNames(lapply(recipients,function(r) fm_mask_receiver(config,r)),recipients)
  rm(keys,secret)
  fun <- function(values,recipient,tag) {
    if (length(values)!=length(roster)) stop("Incomplete contribution roster.")
    if (is.null(names(values)) || !identical(names(values),roster)) stop("Contributions must be named in roster order.")
    messages <- lapply(roster,function(id) clients[[id]](values[[id]],recipient,tag))
    receivers[[recipient]](messages,tag)
  }
  attr(fun,"encoding_scale") <- scale
  attr(fun,"per_aggregate_rounding_bound") <- length(roster)/(2*scale)
  attr(fun,"session") <- config$session
  fun
}
